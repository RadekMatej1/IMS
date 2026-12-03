// Entry point: loads a field, a storm and run settings, runs the simulation
// and prints the water and sediment balance over time.
//
// usage: ./model <field folder> <storm.csv> <settings.txt>
// Maps of the result are written to output/ (see write_maps).

#include "cell.hpp"
#include "grid.hpp"
#include "input.hpp"
#include "type.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>

namespace {

// Running totals over the whole field
struct totals_t {
  double rain_in = 0.0;      // rain that fell on non-drain cells [m3]
  double out = 0.0;          // water that left through drain cells [m3]
  double sediment_out = 0.0; // sediment that left through drain cells [kg]
  double eroded = 0.0;       // soil picked up by the water [kg]
  double deposited = 0.0;    // sediment dropped by the water [kg]
};


// Number of cells that get rain (all cells except drains)
uint count_field_cells(Grid &grid) {
  uint n = 0;
  for (uint r = 0; r < grid.get_rows(); r++) {
    for (uint c = 0; c < grid.get_cols(); c++) {
      if (!grid(r, c).is_drain_cell()) {
        n++;
      }
    }
  }
  return n;
}

/* Grain size used for settling on surfaces without their own (asphalt):
 * area-weighted mean d50 of the field's other surfaces [m]
 */
double mean_d50(const field_t &field, double fallback) {
  double sum = 0.0;
  long n = 0;
  for (double id : field.soil.values) {
    double d = field.soils.at(static_cast<int>(id)).granularity;
    if (d > 0.0) {
      sum += d;
      n++;
    }
  }
  return n > 0 ? sum / n : fallback;
}

/* One time step of the whole grid. The new state ends up in current
 * 1) rain + infiltration on current
 * 2) flow: copies current into next, then writes new water and sediment
 * 3) erosion: water picks up / drops soil in each cell (next)
 * 4) counts and removes what flowed into drains
 */
void time_step(Grid &current, Grid &next, config_t &cfg, totals_t &tot) {
  for (uint r = 0; r < current.get_rows(); r++) {
    for (uint c = 0; c < current.get_cols(); c++) {
      current(r, c).rain_step(cfg);
    }
  }

  Cell::water_flow_step(current, next, &cfg);

  if (cfg.erosion) {
    Cell::erosion_step(current, next, &cfg, tot.eroded, tot.deposited);
  }

  for (uint r = 0; r < next.get_rows(); r++) {
    for (uint c = 0; c < next.get_cols(); c++) {
      next(r, c).empty_drain(tot.out, tot.sediment_out, &cfg);
    }
  }

  std::swap(current, next);
}


void print_run_info(const field_t &field, const storm_t &storm,
                    const settings_t &set, Grid &grid, uint field_cells) {
  double cell_size = field.dem.cell_size;
  std::printf("field    %s: %u x %u cells of %.2f m, %u field cells (%.2f ha)\n",
              field.name.c_str(), grid.get_cols(), grid.get_rows(), cell_size,
              field_cells, field_cells * cell_size * cell_size / 1e4);
  std::printf("storm    %s: %.1f mm in %.0f min\n", storm.name.c_str(),
              storm.total_mm(), storm.end_s() / 60.0);
  std::printf("settings %s: alpha %.2g, longest step %.3g s, initial saturation "
              "%.2f, erosion %s\n\n",
              set.name.c_str(), set.alpha, set.dt_max_s,
              set.initial_saturation, set.erosion != 0.0 ? "on" : "off");
  std::printf("%7s %10s %10s %10s %10s %10s %9s %9s | %10s %10s %10s %10s "
              "%9s, %s\n",
              "t[min]", "rain[mm/h]", "rain[m3]", "surf[m3]", "soil[m3]",
              "out[m3]", "bal[%]", "hmax[mm]", "eroded[kg]", "depos[kg]",
              "carried[kg]", "sed_out[kg]", "sbal[%]", "saturation");
}

/* One line of the table.
 * Water: time, rain intensity, water that fell / is on the surface / soaked
 * in / left, water balance error, deepest water.
 * Sediment: picked up, dropped, carried in the water now, left the field,
 * sediment balance error
 */
void print_summary(double t, const config_t &cfg, Grid &grid,
                   const totals_t &tot) {
  double cell_area = cfg.cell_size * cfg.cell_size;
  double surface = 0.0, soil = 0.0, max_depth = 0.0, carried = 0.0;
  for (uint r = 0; r < grid.get_rows(); r++) {
    for (uint c = 0; c < grid.get_cols(); c++) {
      Cell &cell = grid(r, c);
      surface += cell.get_water() * cell_area;
      soil += cell.get_infiltrated() * cell_area;
      carried += cell.get_sediment();
      if (!cell.is_drain_cell()) {
        max_depth = std::max(max_depth, cell.get_water());
      }
    }
  }
  // Every m3 of rain must be on the surface, in the soil or out
  double balance = tot.rain_in - surface - soil - tot.out;
  double balance_pct = tot.rain_in > 0.0 ? 100.0 * balance / tot.rain_in : 0.0;
  // Every kg picked up must be dropped again, still in the water, or out
  double sed_balance = tot.eroded - tot.deposited - carried - tot.sediment_out;
  double sed_balance_pct =
      tot.eroded > 0.0 ? 100.0 * sed_balance / tot.eroded : 0.0;
  Cell &random_cell = grid(4, 6);
  double cell_saturation = random_cell.get_saturation();

  std::printf("%7.1f %10.1f %10.3f %10.3f %10.3f %10.3f %9.4f %9.2f | %10.2f "
              "%10.2f %10.2f %10.2f %9.4f %f\n",
              t / 60.0, cfg.rain_intensity * 3.6e6, tot.rain_in, surface, soil, 
              tot.out, balance_pct, max_depth * 1000.0, tot.eroded,
              tot.deposited, carried, tot.sediment_out, sed_balance_pct, cell_saturation);
}

/* Final lines: water and soil that left the field, deepest erosion and
 * highest deposit
 * @param dz_mm - terrain change per cell [mm]
 */
void print_result(const totals_t &tot, const raster_t &dz_mm, Grid &grid,
                  uint field_cells, double cell_area) {
  double runoff_coef = tot.rain_in > 0.0 ? tot.out / tot.rain_in : 0.0;
  double area_ha = field_cells * cell_area / 1e4;
  double min_dz = 0.0, max_dz = 0.0;
  for (uint r = 0; r < grid.get_rows(); r++) {
    for (uint c = 0; c < grid.get_cols(); c++) {
      if (!grid(r, c).is_drain_cell()) {
        min_dz = std::min(min_dz, dz_mm.at(r, c));
        max_dz = std::max(max_dz, dz_mm.at(r, c));
      }
    }
  }
  std::printf("\nwater: rain %.3f m3, out %.3f m3 (runoff coefficient %.3f)\n",
              tot.rain_in, tot.out, runoff_coef);
  std::printf("soil:  eroded %.1f kg, deposited %.1f kg, left the field %.1f "
              "kg = %.3f t/ha\n",
              tot.eroded, tot.deposited, tot.sediment_out,
              area_ha > 0.0 ? tot.sediment_out / 1000.0 / area_ha : 0.0);
  std::printf("       deepest erosion %.1f mm, highest deposit %.1f mm\n",
              -min_dz, max_dz);
}

// Last part of a path without extension: "data/fields/valley/" -> "valley"
std::string short_name(const std::string &path) {
  std::filesystem::path p(path);
  if (p.filename().empty()) {
    p = p.parent_path(); // path ended with '/'
  }
  return p.stem().string();
}

/* Writes the result maps to output/:
 *   <run>_dz_mm.asc      terrain change [mm], erosion < 0, deposition > 0
 *   <run>_dem_after.asc  terrain after the run (input for a second storm)
 * <run> = field_storm_settings
 */
void write_maps(const field_t &field, const storm_t &storm,
                const settings_t &set, Grid &grid, const raster_t &dz_mm) {
  std::string run_name = short_name(field.name) + "_" +
                         short_name(storm.name) + "_" + short_name(set.name);
  std::filesystem::create_directories("output");
  std::string dz_path = "output/" + run_name + "_dz_mm.asc";
  std::string dem_path = "output/" + run_name + "_dem_after.asc";

  raster_t dem_after = field.dem;
  for (uint r = 0; r < grid.get_rows(); r++) {
    for (uint c = 0; c < grid.get_cols(); c++) {
      dem_after.values[r * dem_after.cols + c] = grid(r, c).get_height();
    }
  }
  write_asc(dz_path, dz_mm);
  write_asc(dem_path, dem_after);
  std::printf("maps:  %s\n       %s\n", dz_path.c_str(), dem_path.c_str());
}


void run(const field_t &field, const storm_t &storm, const settings_t &set) {
  config_t cfg{.cell_size = field.dem.cell_size,
               .dt = set.dt_max_s,
               .h_min = set.h_min,
               .rain_intensity = 0.0};
  cfg.erosion = set.erosion != 0.0;
  cfg.default_d50 = mean_d50(field, cfg.default_d50);
  double cell_area = cfg.cell_size * cfg.cell_size;

  // The cells point into field.soils, so field must outlive the grids
  Grid current = build_grid(field, set.initial_saturation);
  Grid next = current;
  uint field_cells = count_field_cells(current);

  double t_end = storm.end_s() + set.after_storm_min * 60.0;
  double output_every = set.output_every_min * 60.0;

  totals_t tot;
  print_run_info(field, storm, set, current, field_cells);
  cfg.rain_intensity = storm.intensity_at(0.0);
  print_summary(0.0, cfg, current, tot);

  double t = 0.0;
  long steps = 0;
  long outputs = 1; // number of the next table row
  double smallest_dt = set.dt_max_s;
  while (t < t_end) {
    double dt = Cell::stable_dt(current, &cfg, set.alpha, set.dt_max_s);
    smallest_dt = std::min(smallest_dt, dt);

    // Steps must end exactly at the next table row, rain change or the end.
    // If the event is less than 2 steps away, split the rest in two, so no
    // tiny step is left over
    double next_output = std::min(outputs * output_every, t_end);
    double event = std::min(next_output, storm.next_change(t));
    double left = event - t;
    bool at_event = left <= dt;
    if (at_event) {
      dt = left;
    } else if (left < 2.0 * dt) {
      dt = 0.5 * left;
    }
    cfg.dt = dt;

    // The rain does not change inside a step, its middle is always inside the
    // right interval
    cfg.rain_intensity = storm.intensity_at(t + 0.5 * dt);
    tot.rain_in += cfg.rain_intensity * dt * cell_area * field_cells;

    time_step(current, next, cfg, tot);
    steps++;
    t = at_event ? event : t + dt; // land on the event exactly

    if (t >= next_output) {
      print_summary(t, cfg, current, tot);
      outputs++;
    }
  }
  std::printf("\n%ld time steps, smallest %.3g s, average %.3g s\n", steps,
              smallest_dt, t_end / steps);

  // Terrain change [mm] = height now - height at the start
  raster_t dz_mm = field.dem;
  for (uint r = 0; r < current.get_rows(); r++) {
    for (uint c = 0; c < current.get_cols(); c++) {
      dz_mm.values[r * dz_mm.cols + c] =
          (current(r, c).get_height() - field.dem.at(r, c)) * 1000.0;
    }
  }
  print_result(tot, dz_mm, current, field_cells, cell_area);
  write_maps(field, storm, set, current, dz_mm);
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 4) {
    std::cerr << "usage: " << argv[0]
              << " <field folder> <storm.csv> <settings.txt>\n"
              << "e.g.:  " << argv[0]
              << " data/fields/valley data/storms/torrential_30min.csv "
                 "data/settings/dry.txt\n";
    return 1;
  }

  try {
    // Load everything first; any bad file stops here with a clear message
    field_t field = read_field(argv[1]);
    storm_t storm = read_storm(argv[2]);
    settings_t settings = read_settings(argv[3]);

    run(field, storm, settings);
  } catch (const std::exception &e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
