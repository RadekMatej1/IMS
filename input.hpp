#pragma once
#include "grid.hpp"
#include "type.hpp"
#include <map>
#include <string>
#include <vector>

/* Readers for the input files in data/ (see PROJECT.md section 5).
 * Every reader throws std::runtime_error with the file name and line number
 * when a file is missing or wrong, so main() can print it and stop.
 */

// One ESRI ASCII Grid (.asc) map. Row 0 = first data row in the file = north
struct raster_t {
  uint rows = 0;
  uint cols = 0;
  double cell_size = 0.0; // [m]
  double xll = 0.0;       // x of the lower-left corner (map position) [m]
  double yll = 0.0;       // y of the lower-left corner [m]
  double nodata = -9999.0;
  std::vector<double> values; // rows * cols, row by row

  double at(uint r, uint c) const { return values[r * cols + c]; }
};

/* Reads an .asc file
 * @param path - path to the file
 */
raster_t read_asc(const std::string &path);

/* Writes an .asc file (same format as read_asc reads), so results can be
 * opened in QGIS on top of the input maps
 * @param path - path to the file, overwritten if it exists
 */
void write_asc(const std::string &path, const raster_t &raster);

/* Reads soils.csv: one row per soil/surface id, columns matched by header name
 * (id, name, porosity, manning, K_s, suction_psi, critical_shear,
 * erodibility_kr, manning_soil, erodibility_ki, canopy_cover, canopy_height,
 * ground_cover, clay, sand, organic, field_capacity, roots_live, roots_dead,
 * days_since_tillage, roughness), so their order does not matter
 * @returns map id -> soil parameters
 */
std::map<int, soil_t> read_soils(const std::string &path);

// Storm hyetograph: rain intensity in time, same for the whole field
struct storm_t {
  std::string name;
  std::vector<double> t_start_s;     // interval start [s]
  std::vector<double> t_end_s;       // interval end [s]
  std::vector<double> intensity_m_s; // rain intensity [m/s]

  // Rain intensity [m/s] at time t [s]; 0 outside all intervals
  double intensity_at(double t) const;
  // Time when the last interval ends [s]
  double end_s() const;
  // First time after t when the rain starts, stops or changes [s];
  // infinity if it does not change any more
  double next_change(double t) const;
  // Total rain depth of the storm [mm]
  double total_mm() const;
};

/* Reads a storm .csv with columns t_start_min, t_end_min, intensity_mm_h.
 * Intervals must be in time order and must not overlap; gaps mean no rain
 */
storm_t read_storm(const std::string &path);

// Run settings (data/settings/*.txt)
struct settings_t {
  std::string name;               // file it was read from
  double alpha = 0.5;             // time step safety factor (Bates eq. 14)
  double dt_max_s = 0.5;          // longest allowed time step [s]
  double output_every_min = 5.0;  // summary output interval [min]
  double after_storm_min = 90.0;  // simulated time after the rain ends [min]
  double initial_saturation = 0.0; // soil wetness at storm start (0-1)
  double h_min = 1e-5;            // no flow below this depth [m]
  double erosion = 1.0;           // 1 = erosion on, 0 = water only
};

/* Reads a settings file of "key = value" lines, '#' starts a comment.
 * Missing keys keep the defaults above; an unknown key is an error (typo)
 */
settings_t read_settings(const std::string &path);

// Everything that describes one field (one folder in data/fields/)
struct field_t {
  std::string name;
  raster_t dem;        // terrain elevation [m a.s.l.]
  raster_t soil;       // soil/surface id per cell
  raster_t soil_depth; // soil thickness above bedrock [m]
  raster_t drain;      // 1 = inner drain cell, 0 = normal; empty if the
                       // field has no drain_cell.asc (edges are drains anyway)
  std::map<int, soil_t> soils;
};

/* Reads dem.asc, soil.asc, soil_depth.asc, soils.csv and the optional
 * drain_cell.asc from a field folder and checks that they fit together (same
 * grid size and cell size, every soil id exists, no NODATA, depths >= 0,
 * drain is 0 or 1)
 * @param dir - path to the field folder
 */
field_t read_field(const std::string &dir);

/* Creates the grid of cells for a field and starts the storm in every cell.
 * All edge cells become drains, plus the 1s from drain_cell.asc.
 * The cells point into field.soils, so the field must outlive the grid
 */
Grid build_grid(const field_t &field, double initial_saturation);
