#include "cell.hpp"
#include "grid.hpp"
#include "type.hpp"
#include <string>
#include <unordered_map>

int main() {
  config_t cfg{.cell_size = 1.0, .dt = 0.05, .rain_intensity = 2.78e-6};

  std::unordered_map<std::string, soil_t> soils;
  soils["grass"] = {0.45, 0.030, 0.0001, 1.0e-5, 0.15, 1.5, 0.005};

  Cell default_tile(100.0, 95.0, &soils.at("grass"));
  Grid current(200, 200, default_tile);
  Grid next = current;

  // Make the water rain for every tile
  for (uint i = 0; i < current.get_rows(); i++) {
    for (uint j = 0; j < current.get_cols(); j++) {
      current(i, j).rain_step(cfg);
    }
  }
  // Calculate water flow (sediment and water column height)
  Cell::water_flow_step(current, next, &cfg);
  next(180, 100).get_water_col();
  return 0;
}
