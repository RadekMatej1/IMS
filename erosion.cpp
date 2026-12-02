// Erosion and deposition. Part of class Cell.
//
// Order inside one time step (see time_step in model.cpp):
//   water_flow_step  - water moves over the 4 edges and carries its sediment
//   erosion_step     - flowing water picks up soil / drops sediment (per cell)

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

} // namespace

void Cell::erode_deposit(double u, double flow_depth, const config_t *cfg,
                         double &eroded_kg, double &deposited_kg) {
  double area = cfg->cell_size * cfg->cell_size;
  double rho_b = soil_type->bulk_density(); // dry soil [kg/m3]
  double h = water_col_height;

  double deposit = 0.0;
  double detach = 0.0;

  if (h <= cfg->h_min) {
    deposit = sediment_mass; // too thin to flow, everything settles
  } else {
    double d = soil_type->granularity > 0.0 ? soil_type->granularity
                                            : cfg->default_d50;
    // Shear stress of the flowing water (Manning friction). u and flow_depth
    // are those of the flow itself, not the depth left in the cell afterwards
    double tau = 0.0;
    double q = 0.0; // flow per metre of width [m2/s]
    if (flow_depth > cfg->h_min) {
      double n = soil_type->manning;
      tau = cfg->water_density * cfg->gravity * n * n * u * u /
            std::cbrt(flow_depth);
      q = u * flow_depth;
    }

    // Soil in the cell's water when it is exactly full (G = Tc) [kg].
    // G = c * q, so full means concentration c = Tc / q
    double full_mass = 0.0;
    if (q > 0.0) {
      full_mass = transport_capacity(tau, d, cfg) / q * h * area;
    }

    // Either drop or pick up, never both. Exact solution over dt, so the
    // water ends up closer to full_mass but never jumps past it
    if (sediment_mass > full_mass) {
      // WEPP 11.2.4: Df = beta Vf / q (Tc - G), rain stirs the water up
      double stirring = cfg->rain_intensity > 0.0 ? 0.5 : 1.0;
      double rate = stirring * settling_velocity(d, cfg) / h; // [1/s]
      deposit = (sediment_mass - full_mass) * -std::expm1(-rate * cfg->dt);
    } else if (full_mass > 0.0 && tau > soil_type->critical_shear) {
      // WEPP 11.2.2, 11.2.3: Df = Kr (tau - tau_c) (1 - G / Tc)
      double Dc = soil_type->erodibility_kr * (tau - soil_type->critical_shear);
      detach = (full_mass - sediment_mass) *
               -std::expm1(-Dc * area * cfg->dt / full_mass);
      // cannot take more soil than there is above the bedrock
      double soil_left = std::max(0.0, height - bedrock_height) * area * rho_b;
      detach = std::min(detach, soil_left);
    }
  }

  sediment_mass += detach - deposit;
  height += (deposit - detach) / (rho_b * area);
  eroded_kg += detach;
  deposited_kg += deposit;
}

void Cell::erosion_step(Grid &curr_grid, Grid &next_grid, const config_t *cfg,
                        double &eroded_kg, double &deposited_kg) {
  uint rows = next_grid.get_rows();
  uint cols = next_grid.get_cols();

  // Depth of the water crossing the edge of two cells, same as in
  // calculate_flow (Bates 2010)
  auto edge_depth = [](const Cell &a, const Cell &b) {
    return std::max(a.height + a.water_col_height,
                    b.height + b.water_col_height) -
           std::max(a.height, b.height);
  };

  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      Cell &cell = next_grid(row, col);
      if (cell.is_drain) {
        continue;
      }
      const Cell &here = curr_grid(row, col); // before the flow step

      double sum_q = 0.0;  // sum of |q| over the edges
      double sum_qh = 0.0; // sum of |q| * depth, for the mean flow depth
      // Speed of the water crossing one edge, u = q / depth of that flow
      auto edge_speed = [&](double q, const Cell &neighbour) {
        double depth = edge_depth(here, neighbour);
        if (depth <= cfg->h_min) {
          return 0.0;
        }
        sum_q += std::abs(q);
        sum_qh += std::abs(q) * depth;
        return q / depth;
      };

      // + = towards east / north; edges of the map have no flow
      double u_east = 0.0, u_west = 0.0, u_north = 0.0, u_south = 0.0;
      if (col + 1 < cols) {
        u_east = edge_speed(cell.east_flow_rate, curr_grid(row, col + 1));
      }
      if (col > 0) {
        u_west = edge_speed(next_grid(row, col - 1).east_flow_rate,
                            curr_grid(row, col - 1));
      }
      if (row > 0) {
        u_north = edge_speed(cell.north_flow_rate, curr_grid(row - 1, col));
      }
      if (row + 1 < rows) {
        u_south = edge_speed(next_grid(row + 1, col).north_flow_rate,
                             curr_grid(row + 1, col));
      }

      // All 4 edges together, so diagonal flow gets its full speed
      double u = std::hypot(0.5 * (u_west + u_east), 0.5 * (u_south + u_north));
      double flow_depth = sum_q > 0.0 ? sum_qh / sum_q : 0.0;
      cell.erode_deposit(u, flow_depth, cfg, eroded_kg, deposited_kg);
    }
  }
}
