#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/types.h>
#include <unordered_map>
#include <algorithm>

struct config_t {
  double cell_size; // Size of the cell [m] (cells are square)
  double dt; // Delta time [s]
  double gravity = 9.81; // Gravity acceleration constant
  double water_density = 1000.0; // Density of water
  double h_min = 0.001; // Minimum height of water
  double q_min = 1e-7; // How low can the water flow go 
  double rain_intensity; // Intensity of the rain [m/s]
};

struct soil_t {
  double porosity; // Percentige of air pores in the soil (table value)
  double manning; // Manning koeficient of the soil type (table value)
  double granularity; // Granularity of the soil [m] (table value)
  double K_s; // Saturated hydraulic conductivity [m/s] (table value)
  double suction_psi; // Capillary suction [m] (table value)
  double critical_shear;  // tau_c [Pa] (table value)
  double erodibility_kr;  // K_r [s/m] (table value)
  double bulk_density() const {
    return 2650.0 * (1.0 - porosity);
  }
};


class Cell {
private:
  double height;           // Height above the sea level in meters
  double water_col_height; // Height of water column on the cell in meters
  double soil_granularity; // Characteristic soil granularity in meters
  double soil_saturation;  // Relative saturation of the soil in range 0-1 where
                           // 0 is dry soil
  double sediment_mass;    // Mass of the sediment in the water column
  double north_flow_rate;  // Flow rate on the north (top) of the cell, positive
                           // num indicates flow to the north ↑
  double east_flow_rate; // Flow rate on the east (right) of the cell, positive
                         // num indicates flow to the east ->
  double bedrock_height; // The height above sea level of the bedrock
  const soil_t *soil_type; // Type of soil of the cell (asphalt, grass etc.)
  
  void apply_infiltration(const soil_t& soil, const config_t& cfg) {
    double dt = cfg.dt;
    double soil_thickness = height - bedrock_height;
    
    // Check if the soil type can absorb water
    if (soil.K_s <= 0.0 || soil_thickness <= 1e-6 || water_col_height <= 0.0) {
      return;
    }

    double theta_e = soil.porosity;
    double max_storage = theta_e * soil_thickness; // How much water can the cell absorb

    constexpr double F_MIN = 1e-3; // How much water is in soil at the begining
    double F = std::max(F_MIN, soil_saturation * max_storage);
    
    // Potencional velocity of the soil to absorb water (Green-Ampta)
    double f_potential =
        soil.K_s * (1.0 + ((soil.suction_psi + water_col_height) * theta_e) / F);

    double deep_drainage = 0.0; // How fast the bedrock drains the water from the soil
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


public:
  // Constructor for the Cell, height and granularity must be set when creating,
  // others are 0
  Cell(double initial_height, double initial_bedrock,
      const soil_t* type)
      : height(initial_height),
        water_col_height(0.0),
        soil_saturation(0.0),
        sediment_mass(0.0),
        north_flow_rate(0.0),
        east_flow_rate(0.0),
        bedrock_height(initial_bedrock),
        soil_type(type) {
          if (!soil_type) {
            throw std::invalid_argument("Cell soil type pointer is null");
          }
        }

  void get_height() {
    std::cout << height << "\n";
  }

};

config_t cfg{
  .cell_size = 1,
  .dt = 0.05,
  .rain_intensity = 1.5e-6
};

int main() {
  // Hashmap of soil types
  std::unordered_map<std::string, soil_t> soil_types;
  soil_types["grass"] = {0.45, 0.030, 0.0001, 1.0e-5, 0.15, 1.5, 0.005};
  
  const soil_t *grass_ptr = &soil_types.at("grass");
  Cell c1(265.3, 263.0, grass_ptr);
  c1.get_height();
  return 0;
}
