// Erosion and deposition. Part of class Cell.
//
// Order inside one time step (see time_step in model.cpp):
//   water_flow_step  - water moves over the 4 edges and carries its sediment
//   erosion_step     - flowing water picks up soil / drops sediment (per cell)
//
// What happens in one cell (erode_deposit):
//   too much soil in the water  -> some of it drops        (deposited_mass)
//   room for more soil          -> water picks up some     (detached_mass)
// "Too much" is decided by how much the water can carry    (full_load)

#include "cell.hpp"
#include "grid.hpp"
#include "type.hpp"
#include <algorithm>
#include <cmath>

namespace {

/* Settling velocity of a grain in still water [m/s]
 * Ferguson & Church (2004): v = R g d^2 / (C1 nu + sqrt(0.75 C2 R g d^3)),
 * R = submerged specific gravity, C1 = 18, C2 = 1.0 (natural grains)
 */
double settling_velocity(double d, const config_t *cfg) {
  constexpr double C1 = 18.0;
  constexpr double C2 = 1.0;
  double R = cfg->sediment_density / cfg->water_density - 1.0;
  double g = cfg->gravity;
  return R * g * d * d /
         (C1 * cfg->water_viscosity + std::sqrt(0.75 * C2 * R * g * d * d * d));
}

/* Critical Shields number: how hard water must push before a grain of size d
 * moves. Soulsby (1997) fit of the Shields curve
 */
double critical_shields(double d, const config_t *cfg) {
  double R = cfg->sediment_density / cfg->water_density - 1.0;
  double nu = cfg->water_viscosity;
  double d_star = d * std::cbrt(R * cfg->gravity / (nu * nu));
  return 0.30 / (1.0 + 1.2 * d_star) +
         0.055 * (1.0 - std::exp(-0.020 * d_star));
}

/* Transport capacity Tc: the most soil the water can carry [kg/s per m width]
 * Yalin (1963), as written in DWEPP, Bulygina et al. (2007), eq. 7-10
 * (eq. 8 is printed there with the two conditions swapped)
 * @param tau - shear stress of the water on the ground [Pa]
 * @param d - grain size [m]
 */
double transport_capacity(double tau, double d, const config_t *cfg) {
  double SG = cfg->sediment_density / cfg->water_density;
  double Y = tau / (cfg->water_density * (SG - 1.0) * cfg->gravity * d);
  double Y_cr = critical_shields(d, cfg);
  if (Y <= Y_cr) {
    return 0.0;
  }
  double delta = Y / Y_cr - 1.0;
  double beta = 2.45 * std::pow(SG, -0.4) * std::sqrt(Y_cr) * delta;
  return 0.635 * SG * d * std::sqrt(cfg->water_density * tau) * delta *
         (1.0 - std::log1p(beta) / beta);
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
  return cfg->water_density * cfg->gravity * n_soil * n_soil * u * u /
         std::cbrt(depth);
}

} // namespace

// Grain size of the soil [m], surfaces without their own use the field's mean
double Cell::grain_size(const config_t *cfg) const {
  return soil_type->granularity > 0.0 ? soil_type->granularity
                                      : cfg->default_d50;
}

// Soil in the cell's water when it is exactly full (G = Tc) [kg].
// G = c * q, so full means concentration c = Tc / q
double Cell::full_load(const flow_t &flow, double tau,
                       const config_t *cfg) const {
  double q = flow.speed * flow.depth; // per metre of width [m2/s]
  if (q <= 0.0) {
    return 0.0; // still water carries nothing
  }
  double area = cfg->cell_size * cfg->cell_size;
  return transport_capacity(tau, grain_size(cfg), cfg) / q * water_col_height *
         area;
}

// Soil that drops in this step [kg], the water has more than it can carry.
// WEPP 11.2.4: Df = beta Vf / q (Tc - G), solved exactly over dt
double Cell::deposited_mass(double full_mass, const config_t *cfg) const {
  double stirring = cfg->rain_intensity > 0.0 ? 0.5 : 1.0; // beta, rain stirs
  double rate = stirring * settling_velocity(grain_size(cfg), cfg) /
                water_col_height; // [1/s]
  return (sediment_mass - full_mass) * -std::expm1(-rate * cfg->dt);
}

// Soil picked up in this step [kg], the water can carry more.
// WEPP 11.2.2, 11.2.3: Df = Kr (tau - tau_c) (1 - G / Tc), exact over dt
double Cell::detached_mass(double full_mass, double tau,
                           const config_t *cfg) const {
  if (full_mass <= 0.0 || tau <= soil_type->critical_shear) {
    return 0.0; // the water cannot carry soil or pushes too weakly
  }
  double area = cfg->cell_size * cfg->cell_size;
  double Dc = soil_type->erodibility_kr * (tau - soil_type->critical_shear);
  double detach = (full_mass - sediment_mass) *
                  -std::expm1(-Dc * area * cfg->dt / full_mass);

  // Cannot take more soil than there is above the bedrock
  double soil_left = std::max(0.0, height - bedrock_height) * area *
                     soil_type->bulk_density();
  return std::min(detach, soil_left);
}

void Cell::erode_deposit(const flow_t &flow, const config_t *cfg,
                         double &eroded_kg, double &deposited_kg) {
  double deposit = 0.0; // [kg]
  double detach = 0.0;  // [kg]

  if (water_col_height <= cfg->h_min) {
    deposit = sediment_mass; // too thin to flow, everything settles
  } else {
    double tau = 0.0;
    if (flow.depth > cfg->h_min) {
      tau = shear_stress(flow.speed, flow.depth, soil_type->manning_soil, cfg);
    }
    double full_mass = full_load(flow, tau, cfg);

    // Either drop or pick up, never both
    if (sediment_mass > full_mass) {
      deposit = deposited_mass(full_mass, cfg);
    } else {
      detach = detached_mass(full_mass, tau, cfg);
    }
  }

  // Move the soil between the ground and the water
  double area = cfg->cell_size * cfg->cell_size;
  sediment_mass += detach - deposit;
  height += (deposit - detach) / (soil_type->bulk_density() * area);
  eroded_kg += detach;
  deposited_kg += deposit;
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
                        double &eroded_kg, double &deposited_kg) {
  for (uint row = 0; row < next_grid.get_rows(); row++) {
    for (uint col = 0; col < next_grid.get_cols(); col++) {
      Cell &cell = next_grid(row, col);
      if (cell.is_drain) {
        continue;
      }
      flow_t flow = flow_through(curr_grid, next_grid, row, col, cfg);
      cell.erode_deposit(flow, cfg, eroded_kg, deposited_kg);
    }
  }
}
