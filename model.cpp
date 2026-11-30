#include "cell.hpp"
#include "grid.hpp"
#include "type.hpp"
#include <string>
#include <unordered_map>

int main() {
  config_t cfg{.cell_size = 1.0, .dt = 0.05, .rain_intensity = 2.78e-4};

  std::unordered_map<std::string, soil_t> soils;
  soils["grass"] = {0.45, 0.030, 0.0001, 1.0e-5, 0.15, 1.5, 0.005};

  Cell default_tile(100.0, 95.0, &soils.at("grass"));
  Grid current(200, 200, default_tile);
  for (uint i = 0; i < current.get_rows(); i++) {
    for (uint j = 0; j < current.get_cols(); j++) {
      double z = 100.0 - 0.5 * i; // spád 0.5 m na každou buňku (5% sklon)
      current(i, j) = Cell(z, z - 5.0, &soils.at("grass"));
    }
  }
  Grid next = current;
  for (int step = 0; step < 300; step++) {
    for (uint i = 0; i < current.get_rows(); i++) {
      for (uint j = 0; j < current.get_cols(); j++) {
        current(i, j).rain_step(cfg);
        next(i, j).set_soil_saturation(current(i, j).get_saturation());
      }
    }
    Cell::water_flow_step(current, next, &cfg);

    if (step >= 180 && step % 20 == 0) {
      std::cout << "Step " << step << " | top (0,100): ";
      next(0, 100).get_water_col();
      std::cout << " | mid (100,100): ";
      next(100, 100).get_water_col();
      std::cout << " | bot (199,100): ";
      next(199, 100).get_water_col();
    }
    std::swap(current, next);
  }

  return 0;
}
