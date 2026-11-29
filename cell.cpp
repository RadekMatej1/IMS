#include "cell.h"
#include "grid.h"

void Cell::apply_infiltration(const config_t &cfg) {
  double dt = cfg.dt;
  double soil_thickness = height - bedrock_height;

  // Check if the soil type can absorb water
  if (soil_type->K_s <= 0.0 || soil_thickness <= 1e-6 ||
      water_col_height <= 0.0) {
    return;
  }

  double theta_e = soil_type->porosity;
  double max_storage =
      theta_e * soil_thickness; // How much water can the cell absorb

  constexpr double F_MIN = 1e-3; // How much water is in soil at the begining
  double F = std::max(F_MIN, soil_saturation * max_storage);

  // Potencional velocity of the soil to absorb water (Green-Ampta)
  double f_potential =
      soil_type->K_s *
      (1.0 + ((soil_type->suction_psi + water_col_height) * theta_e) / F);

  // How fast the bedrock drains the water from the soil
  double deep_drainage = 0.0;
  double water_avail_rate = water_col_height / dt;
  double pore_space_rate =
      (max_storage * (1.0 - soil_saturation)) / dt + deep_drainage;

  double f_actual = std::min({f_potential, water_avail_rate, pore_space_rate});
  f_actual = std::max(0.0, f_actual);

  // New water column height and soil saturation
  water_col_height = std::max(0.0, water_col_height - f_actual * dt);

  double delta_theta = ((f_actual - deep_drainage) * dt) / max_storage;
  soil_saturation = std::clamp(soil_saturation + delta_theta, 0.0, 1.0);
}

double Cell::calculate_flow(Cell *neighbour, bool north, const config_t *cfg) {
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

    double numerator = flow - (cfg->gravity * h_flow * cfg->dt *
                               (height_dif / cfg->cell_size));
    double denominator =
        1.0 + (cfg->gravity * h_flow * cfg->dt * std::pow(rough_mean, 2.0) *
               (std::abs(flow) / h_flow));
    return numerator / denominator;
  }
  return 0.0;
}

Cell::Cell(double initial_height, double initial_bedrock, const soil_t *type)
    : height(initial_height), water_col_height(0.0), soil_saturation(0.0),
      sediment_mass(0.0), north_flow_rate(0.0), east_flow_rate(0.0),
      bedrock_height(initial_bedrock), soil_type(type) {
  if (!soil_type) {
    throw std::invalid_argument("Cell soil type pointer is null");
  }
}

void Cell::rain_step(const config_t &cfg) {
  water_col_height += cfg.rain_intensity * cfg.dt;
  apply_infiltration(cfg);
}

void Cell::water_flow_step(Grid &curr_grid, Grid &next_state_grid, uint row,
                           uint col, const Cell &default_tile) {
  Cell north_neighbour = row <= 0 ? default_tile : curr_grid(row - 1, col);
  Cell east_neighbour =
      col >= curr_grid.get_cols() ? default_tile : curr_grid(row, col + 1);
}
