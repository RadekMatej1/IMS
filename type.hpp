#pragma once

struct config_t {
  double cell_size;              // Size of the cell [m] (cells are square)
  double dt;                     // Delta time [s]
  double gravity = 9.81;         // Gravity acceleration constant
  double water_density = 1000.0; // Density of water
  double h_min = 1e-5;          // Minimum height of water
  double q_min = 1e-7;           // How low can the water flow go
  double rain_intensity;         // Intensity of the rain [m/s]

  // Erosion
  bool erosion = true;              // false = water only (for comparison)
  double sediment_density = 2650.0; // density of soil grains [kg/m3]
  double water_viscosity = 1.0e-6;  // kinematic viscosity of water [m2/s]
  double default_d50 = 3.0e-5;      // grain size [m] used for settling on
                                    // surfaces with granularity 0 (asphalt)
};

struct soil_t {
  double porosity;       // Percentige of air pores in the soil (table value)
  double manning;        // Manning koeficient of the soil type (table value)
  double granularity;    // Granularity of the soil [m] (table value)
  double K_s;            // Saturated hydraulic conductivity [m/s] (table value)
  double suction_psi;    // Capillary suction [m] (table value)
  double critical_shear; // tau_c [Pa] (table value)
  double erodibility_kr; // K_r [s/m] (table value)
  double manning_soil;   // Manning of the bare soil without plants (table
                         // value), same as manning if there are no plants
  double bulk_density() const { return 2650.0 * (1.0 - porosity); }
};


