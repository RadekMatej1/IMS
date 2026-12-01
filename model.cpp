// Entry point: loads a field, a storm and run settings, runs the simulation
// and prints the water balance over time.
//
// usage: ./model <field folder> <storm.csv> <settings.txt>

#include "cell.hpp"
#include "grid.hpp"
#include "input.hpp"
#include "type.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <iostream>

namespace {

// Running totals over the whole field
struct totals_t {
  double rain_in = 0.0;      // rain that fell on non-drain cells [m3]
  double out = 0.0;          // water that left through drain cells [m3]
  double sediment_out = 0.0; // sediment that left through drain cells [kg]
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

/* One time step of the whole grid. The new state ends up in current
 * 1) rain + infiltration on current
 * 2) flow: copies current into next, then writes new water and sediment
 * 3) counts and removes what flowed into drains
 */
void time_step(Grid &current, Grid &next, config_t &cfg, totals_t &tot) {
  for (uint r = 0; r < current.get_rows(); r++) {
    for (uint c = 0; c < current.get_cols(); c++) {
      current(r, c).rain_step(cfg);
    }
  }

  Cell::water_flow_step(current, next, &cfg);

  for (uint r = 0; r < next.get_rows(); r++) {
    for (uint c = 0; c < next.get_cols(); c++) {
      next(r, c).empty_drain(tot.out, tot.sediment_out, &cfg);
    }
  }

  std::swap(current, next);
}



void print_run_info(const field_t &field, const storm_t &storm,
                    const settings_t &set, Grid &grid, uint field_cells,
                    long n_steps) {
  double cell_size = field.dem.cell_size;
  std::printf("field    %s: %u x %u cells of %.2f m, %u field cells (%.2f ha)\n",
              field.name.c_str(), grid.get_cols(), grid.get_rows(), cell_size,
              field_cells, field_cells * cell_size * cell_size / 1e4);
  std::printf("storm    %s: %.1f mm in %.0f min\n", storm.name.c_str(),
              storm.total_mm(), storm.end_s() / 60.0);
  std::printf("settings %s: dt %.3g s, initial saturation %.2f, %ld steps\n\n",
              set.name.c_str(), set.dt_s, set.initial_saturation, n_steps);
  std::printf("%7s %10s %10s %10s %10s %10s %9s %9s\n", "t[min]", "rain[mm/h]",
              "rain[m3]", "surf[m3]", "soil[m3]", "out[m3]", "bal[%]",
              "hmax[mm]");
}

/* One line of the table: time, rain intensity, water that fell / is on the
 * surface / soaked in / left, water balance error and the deepest water
 */
void print_summary(double t, const config_t &cfg, Grid &grid,
                   const totals_t &tot) {
  double cell_area = cfg.cell_size * cfg.cell_size;
  double surface = 0.0, soil = 0.0, max_depth = 0.0;
  for (uint r = 0; r < grid.get_rows(); r++) {
    for (uint c = 0; c < grid.get_cols(); c++) {
      Cell &cell = grid(r, c);
      surface += cell.get_water() * cell_area;
      soil += cell.get_infiltrated() * cell_area;
      if (!cell.is_drain_cell()) {
        max_depth = std::max(max_depth, cell.get_water());
      }
    }
  }
  // Every m3 of rain must be on the surface, in the soil or out
  double balance = tot.rain_in - surface - soil - tot.out;
  double balance_pct = tot.rain_in > 0.0 ? 100.0 * balance / tot.rain_in : 0.0;

  std::printf("%7.1f %10.1f %10.3f %10.3f %10.3f %10.3f %9.4f %9.2f\n",
              t / 60.0, cfg.rain_intensity * 3.6e6, tot.rain_in, surface, soil,
              tot.out, balance_pct, max_depth * 1000.0);
}

void print_result(const totals_t &tot) {
  double runoff_coef = tot.rain_in > 0.0 ? tot.out / tot.rain_in : 0.0;
  std::printf("\nrain %.3f m3, out %.3f m3 (runoff coefficient %.3f), "
              "sediment out %.3f kg\n",
              tot.rain_in, tot.out, runoff_coef, tot.sediment_out);
}


void run(const field_t &field, const storm_t &storm, const settings_t &set) {
  config_t cfg{.cell_size = field.dem.cell_size,
               .dt = set.dt_s,
               .h_min = set.h_min,
               .rain_intensity = 0.0};
  double cell_area = cfg.cell_size * cfg.cell_size;

  // The cells point into field.soils, so field must outlive the grids
  Grid current = build_grid(field, set.initial_saturation);
  Grid next = current;
  uint field_cells = count_field_cells(current);

  double t_end = storm.end_s() + set.after_storm_min * 60.0;
  long n_steps = std::lround(t_end / cfg.dt);
  long output_every =
      std::max(1L, std::lround(set.output_every_min * 60.0 / cfg.dt));

  totals_t tot;
  print_run_info(field, storm, set, current, field_cells, n_steps);
  cfg.rain_intensity = storm.intensity_at(0.0);
  print_summary(0.0, cfg, current, tot);

  for (long step = 1; step <= n_steps; step++) {
    // Rain in the middle of the step, so a step that starts exactly on an
    // interval boundary takes the right interval
    double t_mid = (step - 0.5) * cfg.dt;
    cfg.rain_intensity = storm.intensity_at(t_mid);
    tot.rain_in += cfg.rain_intensity * cfg.dt * cell_area * field_cells;

    time_step(current, next, cfg, tot);

    if (step % output_every == 0 || step == n_steps) {
      print_summary(step * cfg.dt, cfg, current, tot);
    }
  }
  print_result(tot);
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
