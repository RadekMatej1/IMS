// Checks the soil loosened by raindrops (Cell::erosion_step):
//   no rain -> nothing, asphalt -> nothing, bare soil -> equals the formula
//   calculated here by hand, plants -> less, bedrock is never dug into.
//
// Run with: make test

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>
// The test has to set the state of the cells directly
#define private public
#include "../cell.hpp"
#undef private
#include "../grid.hpp"

namespace {

const double RAIN = 50.0 / 3.6e6, KI = 4.0e6, DX = 2.0, DT = 0.5;

soil_t bare() {
  soil_t s{};
  s.porosity = 0.45;
  s.manning = s.manning_soil = 0.03;
  s.K_s = 1e-6;
  s.suction_psi = 0.1;
  s.critical_shear = 1e6; // flowing water picks up nothing here
  s.erodibility_kr = 0.0;
  s.erodibility_ki = KI;
  return s;
}

struct result_t {
  double loosened; // [kg]
  double runoff;   // rain that did not soak in, middle cell [m/s]
  double balance;  // ground + water - start [kg], must be 0
  double lowest;   // thinnest soil above the bedrock [m]
};

// One step on 3 x 3 cells with 5 mm of still water, ground drops to the east
result_t step(soil_t soil, double rain, double tan_slope,
              double thickness = 0.5) {
  prepare_soil(soil);
  config_t cfg{.cell_size = DX, .dt = DT, .rain_intensity = rain};
  Grid a(3, 3, Cell(0.0, 0.0, &soil));
  for (int r = 0; r < 3; r++) {
    for (int c = 0; c < 3; c++) {
      double bottom = 100.0 - c * DX * tan_slope;
      a(r, c) = Cell(bottom + thickness, bottom, &soil);
      a(r, c).water_col_height = 0.005;
      a(r, c).start_storm(0.2);
      // 0.1 m soaked in already, otherwise the soil would take all the rain
      a(r, c).infiltrated_total = 0.1;
      a(r, c).rain_step(cfg);
    }
  }
  Grid b = a;
  erosion_totals_t tot;
  Cell::erosion_step(a, b, &cfg, tot);

  result_t res{tot.rain_detached, b(1, 1).runoff_rate, 0.0, 1e9};
  for (int r = 0; r < 3; r++) {
    for (int c = 0; c < 3; c++) {
      res.balance += b(r, c).get_sediment() + (b(r, c).height - a(r, c).height) *
                                                 DX * DX * soil.bulk_density();
      res.lowest = std::min(res.lowest, b(r, c).height - b(r, c).bedrock_height);
    }
  }
  return res;
}

bool all_ok = true;

void check(const char *name, bool ok) {
  std::printf("%-45s %s\n", name, ok ? "OK" : "FAILED");
  all_ok = all_ok && ok;
}

// Never true for 0, so an empty result cannot pass
bool same(double a, double b) {
  return b > 0.0 && std::abs(a - b) <= 1e-6 * b;
}

} // namespace

int main() {
  std::printf("\nSoil loosened by rain\n");
  soil_t soil = bare();

  // Flat bare soil: 9 cells * Ki * 0.2 * rain * runoff * area * dt.
  // 0.2 = slope factor of flat ground (1.05 - 0.85)
  result_t flat = step(soil, RAIN, 0.0);
  double per_slope = 9 * KI * RAIN * flat.runoff * DX * DX * DT;
  check("flat bare soil equals the formula",
        flat.loosened > 0.0 && same(flat.loosened, 0.2 * per_slope));
  // Heights are about 100 m, so each change rounds by about 1e-10 kg
  check("soil mass is kept", std::abs(flat.balance) < 1e-8);

  // 10 % slope: 1.05 - 0.85 * exp(-4 * 0.0995037) = 0.4790958
  check("10 % slope equals the formula",
        same(step(soil, RAIN, 0.1).loosened, 0.4790958 * per_slope));

  check("only part of the rain runs off", flat.runoff > 0.0 && flat.runoff < RAIN);

  check("no rain -> no soil loosened", step(soil, 0.0, 0.1).loosened == 0.0);

  soil_t asphalt{};
  asphalt.manning = asphalt.manning_soil = 0.013;
  asphalt.critical_shear = 1e6;
  check("asphalt -> no soil loosened",
        step(asphalt, RAIN, 0.1, 0.0).loosened == 0.0);

  // Plants: 1 - 2.941 * 0.5 / 0.3 * (1 - exp(-0.34 * 0.3)) = 0.5246832,
  // ground cover exp(-2.5 * 0.1) = 0.7788008
  soil_t plants = bare();
  plants.canopy_cover = 0.5;
  plants.canopy_height = 0.3;
  check("leaves equal the formula", same(step(plants, RAIN, 0.0).loosened,
                                         0.5246832 * flat.loosened));
  plants.ground_cover = 0.1;
  check("leaves + ground cover equal the formula",
        same(step(plants, RAIN, 0.0).loosened,
             0.5246832 * 0.7788008 * flat.loosened));

  // Roots: exp(-0.56 * 0.3) = 0.8453538
  soil_t roots = bare();
  roots.roots_live = 0.2;
  roots.roots_dead = 0.1;
  check("roots equal the formula", same(step(roots, RAIN, 0.0).loosened,
                                        0.8453538 * flat.loosened));

  // Crust after 50 days: crusted K_i = 1000 * (3042 - 3166 * 0.4 - 8816 * 0.02
  // - 2477 * 0.27) = 930490, ratio 0.2326225 of 4e6,
  // 0.2326225 + 0.7673775 * exp(-0.02 * 50) = 0.5149249
  soil_t crust = bare();
  crust.sand = 0.4;
  crust.organic = 0.02;
  crust.field_capacity = 0.27;
  check("fresh soil has no crust",
        same(step(crust, RAIN, 0.0).loosened, flat.loosened));
  crust.days_since_tillage = 50.0;
  check("crust equals the formula", same(step(crust, RAIN, 0.0).loosened,
                                         0.5149249 * flat.loosened));

  // Rough ground. Expected parts come from a separate calculation (see doc.md)
  soil_t loam = bare();
  loam.clay = 0.18;
  loam.sand = 0.42;
  prepare_soil(loam);
  const double loam_part[CLASSES] = {0.0468, 0.0901857565, 0.309814244, 0.397489266, 0.155710734};
  const double loam_fall[CLASSES] = {3.488e-06, 8.9925e-05, 0.000428073777, 0.0249234193, 0.0247658763};
  const double loam_del[CLASSES] = {1, 1, 0.937082651, 0.2, 0.2};
  soil_t rough = loam;
  rough.roughness = 0.02;
  prepare_soil(rough);
  bool parts = true, falls = true, dels = true;
  for (int k = 0; k < CLASSES; k++) {
    parts = parts && same(loam.grains[k].part, loam_part[k]);
    falls = falls && same(loam.grains[k].fall, loam_fall[k]);
    dels = dels && same(rough.grains[k].delivered, loam_del[k]);
  }
  check("pieces of loam equal the USDA code", parts);
  check("settling velocities equal the USDA code", falls);
  check("parts leaving the hollows equal the formula", dels);
  check("rougher ground loses less", step(rough, RAIN, 0.0).loosened <
                                         step(loam, RAIN, 0.0).loosened);

  // Most soil the water can carry, tau = 2 Pa on loam, separate calculation
  config_t tc_cfg{.cell_size = DX, .dt = DT, .rain_intensity = 0.0};
  Cell tc_cell(1.0, 0.0, &loam);
  tc_cell.water_col_height = 0.01;
  Cell::flow_t flow;
  flow.speed = 0.5;
  flow.depth = 0.01;
  double full[CLASSES];
  tc_cell.full_load(flow, 2.0, &tc_cfg, full);
  const double loam_tc[CLASSES] = {0.00529460033, 0.00703116089, 0.0580139035, 0.0279859177, 0.00368909915}; // [kg/s/m]
  bool tcs = true;
  for (int k = 0; k < CLASSES; k++) {
    // full = Tc / q * depth * area
    tcs = tcs && std::abs(full[k] - loam_tc[k] / 0.005 * 0.01 * DX * DX) <=
                     1e-3 * full[k];
  }
  check("carrying limit equals the USDA code", tcs && full[0] > 0.0);

  // Water that is too full drops the large clumps before the clay
  Cell mud(1.0, 0.0, &loam);
  mud.water_col_height = 0.01;
  for (double &mass : mud.sediment) {
    mass = 1.0;
  }
  erosion_totals_t mud_tot;
  mud.erode_deposit(Cell::flow_t{}, 0.0, &tc_cfg, mud_tot);
  check("large clumps drop before clay", mud.sediment[3] < mud.sediment[2] &&
                                             mud.sediment[2] < mud.sediment[0]);

  // Flowing water picks up the soil in the mix of the ground. Clean water,
  // kr = 0.005, tau_c = 1, tau = 2, 4 m2, 0.5 s -> Dc * area * dt = 0.01 kg
  soil_t strong = loam;
  strong.erodibility_kr = 0.005;
  strong.critical_shear = 1.0;
  strong.kr_now = 0.005;
  strong.tau_c_now = 1.0;
  Cell flowing(1.0, 0.0, &strong);
  flowing.water_col_height = 0.01;
  // speed that gives exactly tau = 2 with Manning 0.03, depth 0.01 m
  flow.speed = std::sqrt(2.0 * std::cbrt(0.01) / (9810.0 * 0.03 * 0.03));
  double limit = 0.0;
  for (double tc : loam_tc) {
    limit += tc / (flow.speed * 0.01) * 0.01 * DX * DX;
  }
  double expected = limit * (1.0 - std::exp(-0.01 / limit));
  erosion_totals_t pick_tot;
  flowing.erode_deposit(flow, 0.0, &tc_cfg, pick_tot);
  check("picked up soil equals the formula",
        std::abs(pick_tot.flow_detached - expected) <= 1e-3 * expected &&
            expected > 0.0);
  bool mix = pick_tot.deposited == 0.0;
  for (int k = 0; k < CLASSES; k++) {
    mix = mix && same(flowing.sediment[k],
                      pick_tot.flow_detached * strong.grains[k].part);
  }
  check("picked up soil has the mix of the ground", mix);

  // Full of one kind only: the total is full, so nothing is picked up
  Cell full_cell(1.0, 0.0, &strong);
  full_cell.water_col_height = 0.01;
  full_cell.sediment[3] = 2.0 * limit;
  erosion_totals_t full_tot;
  full_cell.erode_deposit(flow, 0.0, &tc_cfg, full_tot);
  check("full water picks up nothing and drops",
        full_tot.flow_detached == 0.0 && full_tot.deposited > 0.0);

  // K_r and tau_c after 50 days with roots, calculated by hand:
  // K_r = 0.005, crusted 0.00035 - 0.0014 * 0.27 + 0.00068 * 0.40 = 0.000244
  // ratio 0.0488, but at least 0.05
  soil_t old_soil = loam;
  old_soil.erodibility_kr = 0.005;
  old_soil.critical_shear = 2.0;
  old_soil.field_capacity = 0.27;
  old_soil.roots_live = 0.1;
  old_soil.roots_dead = 0.05;
  old_soil.days_since_tillage = 50.0;
  old_soil.roughness = 0.016;
  prepare_soil(old_soil);
  check("K_r equals the formula", same(old_soil.kr_now, 0.00126094322));
  check("tau_c equals the formula", same(old_soil.tau_c_now, 2.92870917));

  // 0.1 um of soil and an extreme erodibility: stops at the bedrock
  soil_t weak = bare();
  weak.erodibility_ki = 1e15;
  result_t thin = step(weak, RAIN, 0.0, 1e-7);
  check("never digs below the bedrock",
        thin.loosened > 0.0 && thin.lowest >= -1e-12);

  std::printf(all_ok ? "PASSED\n" : "FAILED\n");
  return all_ok ? 0 : 1;
}
