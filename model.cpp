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
  double initial_saturation = 0.0; // soil wetness when the storm starts (0-1)
  Grid current(200, 200, default_tile);
  for (uint i = 0; i < current.get_rows(); i++) {
    for (uint j = 0; j < current.get_cols(); j++) {
      double z = 100.0 - 0.5 * i; // spád 0.5 m na každou buňku (5% sklon)
      // Bottom row = drains (open downslope edge), other edges stay closed
      bool drain = (i == current.get_rows() - 1);
      current(i, j) = Cell(z, z - 5.0, &soils.at("grass"), drain);
      current(i, j).start_storm(initial_saturation);
    }
  }
  Grid next = current;
  double water_out_m3 = 0.0;    // total water that left through drains
  double sediment_out_kg = 0.0; // total sediment that left through drains
  for (int step = 0; step < 300; step++) {
    for (uint i = 0; i < current.get_rows(); i++) {
      for (uint j = 0; j < current.get_cols(); j++) {
        current(i, j).rain_step(cfg);
      }
    }
    Cell::water_flow_step(current, next, &cfg);

    // Collect and remove what flowed into drains (new state is in next)
    for (uint i = 0; i < next.get_rows(); i++) {
      for (uint j = 0; j < next.get_cols(); j++) {
        next(i, j).empty_drain(water_out_m3, sediment_out_kg, &cfg);
      }
    }

    if (step >= 180 && step % 20 == 0) {
      std::cout << "Step " << step << " | top (0,100): ";
      next(0, 100).get_water_col();
      std::cout << " | mid (100,100): ";
      next(100, 100).get_water_col();
      std::cout << " | bot (198,100): "; // 199 is now a drain (always 0)
      next(198, 100).get_water_col();
      std::cout << " | water out [m3]: " << water_out_m3 << "\n";
    }
    std::swap(current, next);
  }

  std::cout << "Total water out: " << water_out_m3
            << " m3, sediment out: " << sediment_out_kg << " kg\n";
  return 0;
}
