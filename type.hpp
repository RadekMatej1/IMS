#pragma once

constexpr double GRAVITY = 9.81;           // [m/s2]
constexpr double WATER_VISCOSITY = 1.0e-6; // kinematic [m2/s]

struct config_t {
  double cell_size;              // Size of the cell [m] (cells are square)
  double dt;                     // Delta time [s]
  double water_density = 1000.0; // Density of water
  double h_min = 1e-5;          // Minimum height of water
  double rain_intensity;         // Intensity of the rain [m/s]

  // Erosion
  bool erosion = true;              // false = water only (for comparison)
};

// Soil moved on the whole field since the start [kg]
struct erosion_totals_t {
  double rain_detached = 0.0; // loosened by raindrops
  double flow_detached = 0.0; // picked up by flowing water
  double deposited = 0.0;     // dropped by the water
};

// Soil moves as 5 kinds of pieces: clay, silt, small clumps, large clumps, sand
constexpr int CLASSES = 5;
struct grain_t {
  double part = 0.0;      // part of the loosened soil, all 5 together = 1
  double diameter = 0.0;  // [m]
  double gravity = 0.0;   // density / density of water
  double fall = 0.0;      // settling velocity in still water [m/s]
  double delivered = 1.0; // part of what rain loosens that reaches the flowing
                          // water, the rest stays in hollows (0-1)
};

struct soil_t {
  double porosity;       // Percentige of air pores in the soil (table value)
  double manning;        // Manning koeficient of the soil type (table value)
  double K_s;            // Saturated hydraulic conductivity [m/s] (table value)
  double suction_psi;    // Capillary suction [m] (table value)
  double critical_shear; // tau_c [Pa] (table value)
  double erodibility_kr; // K_r [s/m] (table value)
  double manning_soil;   // Manning of the bare soil without plants (table
                         // value), same as manning if there are no plants
  double erodibility_ki; // K_i, how easily rain loosens bare soil [kg s/m4]
                         // (table value), 0 = rain loosens nothing
  double canopy_cover;   // part of the ground under leaves, 0-1 (table value)
  double canopy_height;  // height of the plants [m] (table value)
  double ground_cover;   // part of the ground covered by plant remains, stems
                         // or stones lying on it, 0-1 (table value)
  double clay;           // part of the soil that is clay, 0-1 (table value)
  double sand;           // part of the soil that is sand, 0-1 (table value)
  double organic;        // part of the soil that is organic matter, 0-1 (table)
  double field_capacity; // water the soil holds against gravity, 0-1 (table)
  double roots_live;     // living roots in the top 15 cm [kg/m2] (table value)
  double roots_dead;     // dead roots in the top 15 cm [kg/m2] (table value)
  double days_since_tillage; // days since the soil was last worked (table)
  double roughness;      // random roughness, height of the bumps [m] (table)
  grain_t grains[CLASSES] = {}; // calculated by prepare_soil
  // Values of this soil today (calculated by prepare_soil)
  double ki_now = 0.0;   // K_i of this soil today, without the effect of slope
  double kr_now = 0.0;     // K_r
  double tau_c_now = 0.0;  // tau_c [Pa]
  double bulk_density() const { return 2650.0 * (1.0 - porosity); }
};

/* Calculates the values of a soil that do not change during a storm.
 *
 * Call it after the table values are set (implemented in soil.cpp)
 */
void prepare_soil(soil_t &soil);
