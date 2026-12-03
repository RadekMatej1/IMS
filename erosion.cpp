// Erosion and deposition. Part of class Cell.
//
// Order inside one time step (see time_step in model.cpp):
//   water_flow_step  - water moves over the 4 edges and carries its sediment
//   erosion_step     - flowing water picks up soil / drops sediment (per cell)
//
// What happens in one cell (erode_deposit):
//   rain falls on it            -> raindrops loosen soil   (rain_detached_mass)
//   room for more soil in total -> water picks up the mix  (detached_mass)
//   too much soil of one kind   -> some of it drops        (deposited_mass)
// "Too much" is decided by how much the water can carry    (full_load)

#include "cell.hpp"
#include "grid.hpp"
#include "type.hpp"
#include <algorithm>
#include <cmath>

namespace {

/* Critical Shields number: how hard water must push before a piece of soil
 * moves. Shields diagram as a table, USDA program code of WEPP (shield.for)
 * @param re - Reynolds number of the piece, sqrt(tau / density) * d / viscosity
 */
double critical_shields(double re) {
  constexpr int N = 8;
  static const double ln_re[N] = {std::log(1.0),   std::log(2.0),
                                  std::log(4.0),   std::log(8.0),
                                  std::log(12.0),  std::log(100.0),
                                  std::log(400.0), std::log(1000.0)};
  static const double ln_y[N] = {std::log(0.0772), std::log(0.0579),
                                 std::log(0.04),   std::log(0.035),
                                 std::log(0.034),  std::log(0.045),
                                 std::log(0.055),  std::log(0.057)};
  double x = std::log(re);
  int i = 1; // line between points i-1 and i, also used beyond the ends
  while (i < N - 1 && x > ln_re[i]) {
    i++;
  }
  double slope = (ln_y[i] - ln_y[i - 1]) / (ln_re[i] - ln_re[i - 1]);
  return std::exp(ln_y[i - 1] + slope * (x - ln_re[i - 1]));
}

/* Transport capacity Tc: the most soil the water can carry, for each kind of
 * piece [kg/s per m width]. Yalin (1963), DWEPP eq. 7-10 (eq. 8 is printed there
 * with the two conditions swapped). Mixture of kinds and the correction for
 * sandy soil: USDA program code of WEPP (yalin.for)
 * @param tau - shear stress of the water on the soil [Pa]
 */
void transport_capacity(double tau, const soil_t &soil, const config_t *cfg,
                        double tc[CLASSES]) {
  std::fill(tc, tc + CLASSES, 0.0);
  if (tau <= 0.0) {
    return;
  }
  double v_star = std::sqrt(tau / cfg->water_density);
  double delta_sum = 0.0;
  double delta[CLASSES] = {}; // how far above the critical push
  for (int k = 0; k < CLASSES; k++) {
    const grain_t &grain = soil.grains[k];
    double Y = tau / (cfg->water_density * (grain.gravity - 1.0) *
                      GRAVITY * grain.diameter);
    double Y_cr =
        critical_shields(v_star * grain.diameter / WATER_VISCOSITY);
    if (Y <= Y_cr) {
      continue; // too heavy to move
    }
    delta[k] = Y / Y_cr - 1.0;
    delta_sum += delta[k];
    double beta =
        2.45 * std::pow(grain.gravity, -0.4) * std::sqrt(Y_cr) * delta[k];
    tc[k] = 0.635 * grain.gravity * grain.diameter * cfg->water_density *
            v_star * delta[k] * (1.0 - std::log1p(beta) / beta);
  }
  if (delta_sum <= 0.0) {
    return;
  }
  double sandy = soil.sand > 0.5
                     ? 0.3 + 0.7 * std::exp(-12.52 * (soil.sand - 0.5))
                     : 1.0;
  for (int k = 0; k < CLASSES; k++) {
    tc[k] *= delta[k] / delta_sum * soil.grains[k].part * CLASSES * sandy;
  }
}

/* Shear stress acting on the soil [Pa]: how hard the water pushes the ground.
 * Total stress * fs/ft (DWEPP eq. 6), the rest acts on plants. With Manning
 * friction fs/ft = (n_soil / n)^2, so n cancels out and only n_soil stays
 * @param u - speed of the water [m/s]
 * @param depth - depth of the flowing water [m]
 * @param n_soil - Manning of the bare soil
 */
double shear_stress(double u, double depth, double n_soil,
                    const config_t *cfg) {
  return cfg->water_density * GRAVITY * n_soil * n_soil * u * u /
         std::cbrt(depth);
}

/* Effect of the slope on soil loosened by rain, WEPP chapter 7 eq. 7.10.10.
 * It is printed there without the minus, which would give negative values on
 * slopes. The USDA program code (soil_adj.for) has the minus
 */
double slope_factor(double sin_slope) {
  return 1.05 - 0.85 * std::exp(-4.0 * sin_slope);
}

} // namespace

// Soil in the cell's water when it is exactly full (G = Tc) [kg].
// G = c * q, so full means concentration c = Tc / q
void Cell::full_load(const flow_t &flow, double tau, const config_t *cfg,
                     double full[CLASSES]) const {
  double q = flow.speed * flow.depth; // per metre of width [m2/s]
  if (q <= 0.0) {
    std::fill(full, full + CLASSES, 0.0); // still water carries nothing
    return;
  }
  transport_capacity(tau, *soil_type, cfg, full);
  double water = water_col_height * cfg->cell_size * cfg->cell_size; // [m3]
  for (int k = 0; k < CLASSES; k++) {
    full[k] *= water / q;
  }
}

// Soil that drops in this step [kg], the water has more than it can carry.
// WEPP 11.2.4: Df = beta Vf / q (Tc - G), solved exactly over dt
double Cell::deposited_mass(int kind, double full_mass,
                            const config_t *cfg) const {
  double stirring = cfg->rain_intensity > 0.0 ? 0.5 : 1.0; // beta, rain stirs
  double rate =
      stirring * soil_type->grains[kind].fall / water_col_height; // [1/s]
  return (sediment[kind] - full_mass) * -std::expm1(-rate * cfg->dt);
}

// Soil of all kinds picked up in this step [kg], the water can carry more.
// WEPP 11.2.2, 11.2.3: Df = Kr (tau - tau_c) (1 - G / Tc), exact over dt.
// G and Tc are totals of all kinds, the soil sticks together
double Cell::detached_mass(double full_total, double tau,
                           const config_t *cfg) const {
  double room = full_total - get_sediment();
  if (room <= 0.0 || tau <= soil_type->tau_c_now) {
    return 0.0; // the water is full or pushes too weakly
  }
  double area = cfg->cell_size * cfg->cell_size;
  double Dc = soil_type->kr_now * (tau - soil_type->tau_c_now);
  double detach = room * -std::expm1(-Dc * area * cfg->dt / full_total);
  return std::min(detach, soil_left(cfg));
}

// Soil loosened by raindrops and washed into the water in this step [kg].
// DWEPP eq. 2: Di = Ki * rain * runoff, here per m2 of the cell, so the rill
// spacing is not needed. Rough ground keeps part of it in hollows
double Cell::rain_detached_mass(int kind, double sin_slope,
                                const config_t *cfg) const {
  const grain_t &grain = soil_type->grains[kind];
  double area = cfg->cell_size * cfg->cell_size;
  double Di = soil_type->ki_now * slope_factor(sin_slope) *
              cfg->rain_intensity * runoff_rate * grain.part * grain.delivered;
  return std::min(Di * area * cfg->dt, soil_left(cfg));
}

double Cell::soil_left(const config_t *cfg) const {
  return std::max(0.0, height - bedrock_height) * cfg->cell_size *
         cfg->cell_size * soil_type->bulk_density();
}

void Cell::move_to_water(int kind, double mass, const config_t *cfg) {
  double area = cfg->cell_size * cfg->cell_size;
  sediment[kind] += mass;
  height -= mass / (soil_type->bulk_density() * area);
}

void Cell::erode_deposit(const flow_t &flow, double sin_slope,
                         const config_t *cfg, erosion_totals_t &tot) {
  if (water_col_height <= cfg->h_min) { // too thin to flow, everything settles
    for (int k = 0; k < CLASSES; k++) {
      tot.deposited += sediment[k];
      move_to_water(k, -sediment[k], cfg);
    }
    return;
  }

  double tau = 0.0;
  if (flow.depth > cfg->h_min) {
    tau = shear_stress(flow.speed, flow.depth, soil_type->manning_soil, cfg);
  }
  double full[CLASSES];
  full_load(flow, tau, cfg, full);

  // 1) Raindrops loosen soil
  double full_total = 0.0;
  for (int k = 0; k < CLASSES; k++) {
    double loosened = rain_detached_mass(k, sin_slope, cfg);
    move_to_water(k, loosened, cfg);
    tot.rain_detached += loosened;
    full_total += full[k];
  }

  // 2) The water picks up soil, in the mix the ground has
  double detach = detached_mass(full_total, tau, cfg);
  for (int k = 0; k < CLASSES; k++) {
    move_to_water(k, detach * soil_type->grains[k].part, cfg);
  }
  tot.flow_detached += detach;

  // 3) Each kind that is over its own limit drops
  for (int k = 0; k < CLASSES; k++) {
    if (sediment[k] > full[k]) {
      double deposit = deposited_mass(k, full[k], cfg);
      move_to_water(k, -deposit, cfg);
      tot.deposited += deposit;
    }
  }
}

double Cell::ground_sin_slope(Grid &grid, uint row, uint col,
                              const config_t *cfg) {
  // Height difference between the two neighbours, or to the one that exists
  uint west = col > 0 ? col - 1 : col;
  uint east = col + 1 < grid.get_cols() ? col + 1 : col;
  uint north = row > 0 ? row - 1 : row;
  uint south = row + 1 < grid.get_rows() ? row + 1 : row;
  double dx = std::max(1u, east - west) * cfg->cell_size;
  double dy = std::max(1u, south - north) * cfg->cell_size;
  double tan_slope =
      std::hypot((grid(row, east).height - grid(row, west).height) / dx,
                 (grid(south, col).height - grid(north, col).height) / dy);
  return tan_slope / std::sqrt(1.0 + tan_slope * tan_slope);
}

Cell::flow_t Cell::flow_through(Grid &curr_grid, Grid &next_grid, uint row,
                                uint col, const config_t *cfg) {
  const Cell &here = curr_grid(row, col); // before the flow step
  double sum_q = 0.0;                     // sum of |q| over the edges
  double sum_qh = 0.0;                    // sum of |q| * depth

  // Speed of the water crossing one edge, u = q / depth. The depth is the one
  // q was calculated from in calculate_flow (Bates 2010)
  auto edge_speed = [&](double q, const Cell &neighbour) {
    double depth = std::max(here.height + here.water_col_height,
                            neighbour.height + neighbour.water_col_height) -
                   std::max(here.height, neighbour.height);
    if (depth <= cfg->h_min) {
      return 0.0;
    }
    sum_q += std::abs(q);
    sum_qh += std::abs(q) * depth;
    return q / depth;
  };

  // + = towards east / north; edges of the map have no flow.
  // A cell stores only its east and north flow, the west and south ones are
  // stored in the neighbours
  double u_east = 0.0, u_west = 0.0, u_north = 0.0, u_south = 0.0;
  if (col + 1 < next_grid.get_cols()) {
    u_east = edge_speed(next_grid(row, col).east_flow_rate,
                        curr_grid(row, col + 1));
  }
  if (col > 0) {
    u_west = edge_speed(next_grid(row, col - 1).east_flow_rate,
                        curr_grid(row, col - 1));
  }
  if (row > 0) {
    u_north = edge_speed(next_grid(row, col).north_flow_rate,
                         curr_grid(row - 1, col));
  }
  if (row + 1 < next_grid.get_rows()) {
    u_south = edge_speed(next_grid(row + 1, col).north_flow_rate,
                         curr_grid(row + 1, col));
  }

  // All 4 edges together, so diagonal flow gets its full speed
  flow_t flow;
  flow.speed = std::hypot(0.5 * (u_west + u_east), 0.5 * (u_south + u_north));
  flow.depth = sum_q > 0.0 ? sum_qh / sum_q : 0.0; // mean, weighted by |q|
  return flow;
}

void Cell::erosion_step(Grid &curr_grid, Grid &next_grid, const config_t *cfg,
                        erosion_totals_t &tot) {
  for (uint row = 0; row < next_grid.get_rows(); row++) {
    for (uint col = 0; col < next_grid.get_cols(); col++) {
      Cell &cell = next_grid(row, col);
      if (cell.is_drain) {
        continue;
      }
      flow_t flow = flow_through(curr_grid, next_grid, row, col, cfg);
      // The old grid, so the result does not depend on the order of cells
      double sin_slope = ground_sin_slope(curr_grid, row, col, cfg);
      cell.erode_deposit(flow, sin_slope, cfg, tot);
    }
  }
}
