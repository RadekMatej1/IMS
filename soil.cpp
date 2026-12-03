// Values of a soil that depend only on the table (soils.csv), not on the storm.
// Formulas: WEPP chapter 7 (Alberts et al. 1995). Limits and the constant that
// the chapter does not print: USDA program code of WEPP (soil_adj.for,
// init_wepp.for, see doc.md).

#include "type.hpp"
#include <algorithm>
#include <cmath>

namespace {

// How fast a crust forms after tillage [1/day] (wp_bconsd in init_wepp.for)
constexpr double CRUST_RATE = 0.02;
// The soil is never protected more than this (soil_adj.for)
constexpr double MIN_FACTOR = 0.03;

// Plants stop raindrops. Canopy eq. 7.10.4, ground cover eq. 7.10.5
double cover_factor(const soil_t &soil) {
  double h = soil.canopy_height;
  // Low leaves stop drops best; under high ones drops gain speed again.
  // For h = 0 the formula becomes 1 - cover
  double fall = h > 0.0 ? 2.941 * -std::expm1(-0.34 * h) / h : 1.0;
  double canopy = 1.0 - soil.canopy_cover * std::min(1.0, fall);
  double ground = std::exp(-2.5 * soil.ground_cover);
  return canopy * ground;
}

// Roots hold the soil. Eq. 7.10.6 and 7.10.7
double root_factor(const soil_t &soil) {
  return std::exp(-0.56 * (soil.roots_live + soil.roots_dead));
}

/* Crust: part of the value of fresh soil left after some days.
 * Same shape in eq. 7.10.8, 7.11.9 and 7.11.14
 * @param ratio - value of a fully crusted soil / value of a fresh one
 */
double crust_factor(double ratio, double days) {
  return ratio + (1.0 - ratio) * std::exp(-CRUST_RATE * days);
}

// Crust for K_i, eq. 7.10.8 and 7.10.9
double crust_factor_ki(const soil_t &soil) {
  double crusted = 1000.0 * (3042.0 - 3166.0 * soil.sand -
                             8816.0 * soil.organic -
                             2477.0 * soil.field_capacity);
  crusted = std::clamp(crusted, 1.0e4, 2.0e6);
  double ratio = std::clamp(crusted / soil.erodibility_ki, 0.1, 1.0);
  return crust_factor(ratio, soil.days_since_tillage);
}

// K_r of this soil today, eq. 7.11.5 - 7.11.10 (without buried plant remains and
// freezing). Roots protect much more against flowing water than against rain
double kr_today(const soil_t &soil) {
  if (soil.erodibility_kr <= 0.0) {
    return 0.0; // asphalt
  }
  double silt = 1.0 - soil.clay - soil.sand;
  double crusted = std::clamp(
      0.00035 - 0.0014 * soil.field_capacity + 0.00068 * silt, 1.0e-5, 0.004);
  double ratio = std::clamp(crusted / soil.erodibility_kr, 0.05, 1.0);
  double factor = std::exp(-3.5 * soil.roots_live - 2.2 * soil.roots_dead) *
                  crust_factor(ratio, soil.days_since_tillage);
  return soil.erodibility_kr * std::max(MIN_FACTOR, factor);
}

// tau_c of this soil today, eq. 7.11.12 - 7.11.15 (without freezing)
double tau_c_today(const soil_t &soil) {
  if (soil.erodibility_kr <= 0.0 || soil.critical_shear <= 0.0) {
    return soil.critical_shear;
  }
  double crusted = std::clamp(
      8.37 - 11.8 * soil.field_capacity - 4.9 * soil.sand, 0.3, 7.0);
  double ratio = std::clamp(crusted / soil.critical_shear, 1.0, 4.0);
  double rough = 1.0 + 8.0 * (std::max(0.006, soil.roughness) - 0.006);
  double factor = rough * crust_factor(ratio, soil.days_since_tillage);
  return soil.critical_shear * std::min(2.0, factor);
}

/* Settling velocity of a piece of soil in still water [m/s]
 * USDA program code of WEPP, falvel.for: Stokes for small pieces, a drag table
 * for larger ones
 */
double fall_velocity(double gravity, double d) {
  static const double ln_re[9] = {-6.90775, -4.60517, -2.30258,
                                  0.0,      2.30258,  4.60517,
                                  6.90775,  9.21034,  11.51292};
  static const double ln_drag[9] = {-4.50986, -1.51413, 0.78846,
                                    3.12676,  6.04025,  9.30565,
                                    13.08154, 17.50439, 22.29188};
  double drag = (gravity - 1.0) * GRAVITY * d * d * d / (WATER_VISCOSITY * WATER_VISCOSITY) * (8.0 / 6.0);
  if (drag < 0.024) {
    return d * d * (gravity - 1.0) * GRAVITY / (18.0 * WATER_VISCOSITY);
  }
  double x = std::log(drag);
  for (int i = 1; i < 9; i++) {
    if (ln_drag[i] > x) {
      double re = std::exp((x - ln_drag[i - 1]) /
                               (ln_drag[i] - ln_drag[i - 1]) *
                               (ln_re[i] - ln_re[i - 1]) +
                           ln_re[i - 1]);
      return re * WATER_VISCOSITY / d;
    }
  }
  return std::exp(ln_re[8]) * WATER_VISCOSITY / d;
}

/* Kinds of pieces the soil breaks into: clay, silt, small clumps, large clumps,
 * sand. Foster, Young & Neibling (1985) as in the USDA program code of WEPP
 * (prtcmp.for)
 */
void set_grains(soil_t &soil) {
  constexpr double LEAST = 0.0001; // every kind has at least this part
  double clay = soil.clay;
  double silt = 1.0 - soil.clay - soil.sand;

  double part[CLASSES];
  double d_mm[CLASSES] = {0.002, 0.010, 0.030, 0.300, 0.200};
  const double gravity[CLASSES] = {2.60, 2.65, 1.80, 1.60, 2.65};
  if (clay > 0.15) {
    d_mm[3] = 2.0 * clay;
  }

  part[0] = std::max(LEAST, 0.26 * clay);
  part[4] = std::max(LEAST, soil.sand * std::pow(1.0 - clay, 5.0));
  // Small clumps
  if (clay <= 0.25) {
    part[2] = 1.8 * clay;
  } else {
    d_mm[2] = clay < 0.60 ? 0.20 * (clay - 0.25) + 0.030 : 0.1;
    part[2] = clay < 0.50 ? 0.45 - 0.6 * (clay - 0.25) : 0.6 * clay;
  }
  part[2] = std::max(LEAST, part[2]);

  // Silt gets what small clumps leave, large clumps get the rest
  auto fill_rest = [&]() {
    part[1] = silt - part[2];
    if (part[1] <= 0.0) {
      part[1] = LEAST;
      part[2] = std::max(LEAST, silt - part[1]);
    }
    part[3] = std::max(LEAST, 1.0 - part[0] - part[1] - part[2] - part[4]);
  };
  fill_rest();

  // Large clumps must hold enough clay, otherwise change the small clumps
  double small_clay = clay > 0.0 && silt > 0.0 ? clay / (clay + silt) : 0.0;
  double large_clay = (clay - part[0] - small_clay * part[2]) / part[3];
  if (part[3] <= LEAST || large_clay < 0.0 || large_clay > 1.0) {
    large_clay = 0.0;
  }
  if (large_clay < 0.95 * 0.5 * clay && small_clay != 0.5 * clay) {
    double f = 0.5 * clay;
    part[2] = std::max(LEAST, (clay - f - part[0] +
                               f * (part[0] + part[1] + part[4])) /
                                  (small_clay - f));
    fill_rest();
  }

  double sum = 0.0;
  for (double p : part) {
    sum += p;
  }
  for (int k = 0; k < CLASSES; k++) {
    grain_t &grain = soil.grains[k];
    grain.part = part[k] / sum;
    grain.diameter = d_mm[k] / 1000.0;
    grain.gravity = gravity[k];
    grain.fall = fall_velocity(grain.gravity, grain.diameter);
  }
}

/* Part of the soil loosened by rain that gets out of the hollows.
 * Described in WEPP chapter 11, numbers from the USDA code (param.for)
 */
double delivered_part(double roughness, double fall) {
  double smooth = std::clamp(1.14 - 23.0 * roughness, 0.0, 1.0);
  double part;
  if (fall < 0.01) {
    part = std::exp(0.0672 + 659.0 * fall) *
           std::pow(smooth, 0.1286 + 2209.0 * fall);
  } else {
    part = 2.5 * smooth - 1.5;
  }
  return std::clamp(part, 0.0, 1.0);
}

} // namespace

void prepare_soil(soil_t &soil) {
  set_grains(soil);
  for (grain_t &grain : soil.grains) {
    grain.delivered = delivered_part(soil.roughness, grain.fall);
  }
  soil.kr_now = kr_today(soil);
  soil.tau_c_now = tau_c_today(soil);
  if (soil.erodibility_ki <= 0.0) {
    soil.ki_now = 0.0; // asphalt
    return;
  }
  double factor =
      cover_factor(soil) * root_factor(soil) * crust_factor_ki(soil);
  soil.ki_now = soil.erodibility_ki * std::max(MIN_FACTOR, factor);
}
