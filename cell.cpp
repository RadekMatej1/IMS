#include "cell.hpp"
#include "grid.hpp"
#include "type.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

void Cell::apply_infiltration(config_t &cfg) {
  double dt = cfg.dt;
  double soil_thickness = height - bedrock_height;

  // Check if the soil type can absorb water
  if (soil_type->K_s <= 0.0 || soil_thickness <= 1e-6) {
    return;
  }

  double theta_s = soil_type->porosity; // water content of saturated soil
  double max_storage =
      theta_s * soil_thickness; // How much water can the cell absorb

  // Green-Ampt: f = K_s * (1 + (psi + h) * delta_theta / F)
  // delta_theta = pore space that was still free when the storm started
  // F = depth soaked in since the storm started (floor avoids division by 0)
  constexpr double F_MIN = 1e-3;
  double delta_theta = theta_s - theta_initial;
  double F = std::max(F_MIN, infiltrated_total);

  // Potencional velocity of the soil to absorb water (Green-Ampt)
  double f_potential =
      (delta_theta > 0.0)
          ? soil_type->K_s *
                (1.0 + ((soil_type->suction_psi + water_col_height) *
                        delta_theta) / F)
          : soil_type->K_s; // soil was already saturated at the start

  // How fast the bedrock drains the water from the soil
  double deep_drainage = 0.1 * soil_type->K_s * soil_saturation;
  double water_avail_rate = water_col_height / dt;
  double pore_space_rate =
      (max_storage * (1.0 - soil_saturation)) / dt + deep_drainage;

  double f_actual = std::min({f_potential, water_avail_rate, pore_space_rate});
  f_actual = std::max(0.0, f_actual);

  // New water column height, soaked-in depth and soil saturation
  water_col_height = std::max(0.0, water_col_height - f_actual * dt);
  infiltrated_total += f_actual * dt;

  double saturation_change = ((f_actual - deep_drainage) * dt) / max_storage;
  soil_saturation = std::clamp(soil_saturation + saturation_change, 0.0, 1.0);
}

double Cell::calculate_flow(Cell *neighbour, bool north, config_t *cfg) {
  // Check for cells on the edge of the grid
  if (!neighbour) {
    return 0.0;
  }
  double h_flow = std::max(height + water_col_height,
                           neighbour->height + neighbour->water_col_height) -
                  std::max(height, neighbour->height);
  if (h_flow > cfg->h_min) {
    double height_dif = (neighbour->height + neighbour->water_col_height) -
                        (height + water_col_height);
    double rough_mean =
        0.5 * (neighbour->soil_type->manning + soil_type->manning);
    double flow = north ? north_flow_rate : east_flow_rate;

    double numerator = flow - (GRAVITY * h_flow * cfg->dt *
                               (height_dif / cfg->cell_size));
    // Bates 2010 eq. 11 takes |q| in the friction from the old flow. Water that
    // has just started moving has no old flow, so it would get no friction in
    // that step. We use the new flow instead: q = numerator / (1 + b |q|),
    // a quadratic equation solved for q. Steady flow is the same in both
    double b = GRAVITY * h_flow * cfg->dt * std::pow(rough_mean, 2.0) /
               std::pow(h_flow, 10.0 / 3.0);
    return 2.0 * numerator /
           (1.0 + std::sqrt(1.0 + 4.0 * b * std::abs(numerator)));
  }
  return 0.0;
}

double Cell::concentration(int kind, config_t *cfg) {
  if (water_col_height > cfg->h_min) {
    return sediment[kind] / (water_col_height * cfg->cell_size * cfg->cell_size);
  }
  return 0.0;
}

Cell::Cell(double initial_height, double initial_bedrock, const soil_t *type,
           bool drain)
    : height(initial_height), water_col_height(0.0), soil_saturation(0.0),
      theta_initial(0.0), infiltrated_total(0.0),
      north_flow_rate(0.0), east_flow_rate(0.0),
      bedrock_height(initial_bedrock), soil_type(type), is_drain(drain) {
  if (!soil_type) {
    throw std::invalid_argument("Cell soil type pointer is null");
  }
}

void Cell::empty_drain(double &water_out_m3, double &sediment_out_kg,
                       const config_t *cfg) {
  if (!is_drain) {
    return;
  }
  water_out_m3 += water_col_height * cfg->cell_size * cfg->cell_size;
  sediment_out_kg += get_sediment();
  water_col_height = 0.0;
  for (double &mass : sediment) {
    mass = 0.0;
  }
}

void Cell::rain_step(config_t &cfg) {
  // Rain on a drain would be counted as outflow, so drains get none
  if (is_drain) {
    return;
  }
  double soaked_before = infiltrated_total;
  water_col_height += cfg.rain_intensity * cfg.dt;
  apply_infiltration(cfg);
  double soaked_rate = (infiltrated_total - soaked_before) / cfg.dt;
  runoff_rate = std::max(0.0, cfg.rain_intensity - soaked_rate);
}

void Cell::start_storm(double initial_saturation) {
  soil_saturation = std::clamp(initial_saturation, 0.0, 1.0);
  theta_initial = soil_saturation * soil_type->porosity;
  infiltrated_total = 0.0;
}


double Cell::stable_dt(Grid &grid, const config_t *cfg, double alpha,
                       double dt_max) {
  uint rows = grid.get_rows();
  uint cols = grid.get_cols();
  double fastest = 0.0; // [m/s]

  // Speed on the edge between two cells: wave speed sqrt(g h) + water speed
  auto check_edge = [&](const Cell &a, const Cell &b, double q) {
    double h_flow = std::max(a.height + a.water_col_height,
                             b.height + b.water_col_height) -
                    std::max(a.height, b.height);
    if (h_flow > cfg->h_min) {
      fastest = std::max(fastest, std::sqrt(GRAVITY * h_flow) +
                                      std::abs(q) / h_flow);
    }
  };

  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      const Cell &cell = grid(row, col);
      // Eq. 14 uses the deepest water on the grid
      fastest = std::max(fastest,
                         std::sqrt(GRAVITY * cell.water_col_height));
      if (col + 1 < cols) {
        check_edge(cell, grid(row, col + 1), cell.east_flow_rate);
      }
      if (row > 0) {
        check_edge(cell, grid(row - 1, col), cell.north_flow_rate);
      }
    }
  }
  if (fastest <= 0.0) {
    return dt_max;
  }
  return std::min(dt_max, alpha * cfg->cell_size / fastest);
}

void Cell::water_flow_step(Grid &curr_grid, Grid &next_state_grid,
                           config_t *cfg) {
  uint rows = curr_grid.get_rows();
  uint cols = curr_grid.get_cols();
  // Start next as a full copy of the current state. The loops below overwrite
  // only flows, water and sediment; everything else (saturation, F, height,
  // drain flag, ...) is carried over, so nothing is lost at the grid swap
  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      next_state_grid(row, col) = curr_grid(row, col);
    }
  }
  // Calculate new flow for each cell
  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      Cell *north_neighbour = (row > 0) ? &curr_grid(row - 1, col) : nullptr;
      Cell *east_neighbour =
          (col + 1 < cols) ? &curr_grid(row, col + 1) : nullptr;
      next_state_grid(row, col).east_flow_rate =
          curr_grid(row, col).calculate_flow(east_neighbour, false, cfg);
      next_state_grid(row, col).north_flow_rate =
          curr_grid(row, col).calculate_flow(north_neighbour, true, cfg);
    }
  }
  // Scale the flow to match the true water column height
  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      double q_north = next_state_grid(row, col).north_flow_rate;
      double q_east = next_state_grid(row, col).east_flow_rate;
      double q_west =
          (col > 0) ? next_state_grid(row, col - 1).east_flow_rate : 0.0;
      double q_south = (row + 1 < rows)
                           ? next_state_grid(row + 1, col).north_flow_rate
                           : 0.0;

      double out_flow = std::max(0.0, q_east) + std::max(0.0, -q_west) +
                        std::max(0.0, q_north) + std::max(0.0, -q_south);

      double out_depth = (out_flow * cfg->dt) / cfg->cell_size;
      if (out_depth > curr_grid(row, col).water_col_height && out_depth > 0.0) {
        double scale = curr_grid(row, col).water_col_height / out_depth;
        if (q_east > 0.0)
          next_state_grid(row, col).east_flow_rate *= scale;
        if (q_north > 0.0)
          next_state_grid(row, col).north_flow_rate *= scale;
        if (q_west < 0.0)
          next_state_grid(row, col - 1).east_flow_rate *= scale;
        if (q_south < 0.0)
          next_state_grid(row + 1, col).north_flow_rate *= scale;
      }
    }
  }

  // Update water column height and sediment in the cell
  for (uint row = 0; row < rows; row++) {
    for (uint col = 0; col < cols; col++) {
      double q_north = next_state_grid(row, col).north_flow_rate;
      double q_east = next_state_grid(row, col).east_flow_rate;
      double q_west =
          (col > 0) ? next_state_grid(row, col - 1).east_flow_rate : 0.0;
      double q_south = (row + 1 < rows)
                           ? next_state_grid(row + 1, col).north_flow_rate
                           : 0.0;

      double net_water_flux = (q_west - q_east + q_south - q_north);
      next_state_grid(row, col).water_col_height =
          curr_grid(row, col).water_col_height +
          (cfg->dt / cfg->cell_size) * net_water_flux;

      for (int kind = 0; kind < CLASSES; kind++) {
        // Concentration of sediment in the water in the cell
        double c_here = curr_grid(row, col).concentration(kind, cfg);
        double sed_flux_east =
            (q_east >= 0.0 || col + 1 >= cols)
                ? (q_east * c_here)
                : (q_east * curr_grid(row, col + 1).concentration(kind, cfg));

        double sed_flux_west =
            (q_west >= 0.0 && col > 0)
                ? (q_west * curr_grid(row, col - 1).concentration(kind, cfg))
                : (q_west * c_here);
        double sed_flux_north =
            (q_north >= 0.0 || row == 0)
                ? (q_north * c_here)
                : (q_north * curr_grid(row - 1, col).concentration(kind, cfg));
        double sed_flux_south =
            (q_south >= 0.0 && row + 1 < rows)
                ? (q_south * curr_grid(row + 1, col).concentration(kind, cfg))
                : (q_south * c_here);
        double net_sed_mass =
            (sed_flux_west - sed_flux_east + sed_flux_south - sed_flux_north) *
            cfg->dt * cfg->cell_size;
        next_state_grid(row, col).sediment[kind] =
            std::max(0.0, curr_grid(row, col).sediment[kind] + net_sed_mass);
      }
    }
  }
}
