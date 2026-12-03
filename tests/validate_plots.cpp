// Compares the model with soil loss measured on 151 plots (2.35 x 8.7 m) under
// artificial rain, data/validation/plots.csv. Nothing is tuned here.
// Only erosion is compared: the runoff of each plot is taken from the
// measurement, so errors in infiltration do not matter.
//
// Run with: make validate

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
// The plots need their runoff set directly
#define private public
#include "../cell.hpp"
#undef private
#include "../grid.hpp"

namespace {

const double WIDTH = 2.35, LENGTH = 8.7, AREA = 21.0;

// Values the measurements do not contain (assumed the same for all plots)
const double PLANT_HEIGHT = 0.3;  // [m]
const double FULL_ROOTS = 0.2;    // living roots where cover is 100 % [kg/m2]
const double DEAD_ROOTS = 0.05;   // [kg/m2]
const double FIELD_CAPACITY = 0.30;
const double ROUGHNESS = 0.010; // random roughness [m]
const double BARE_MANNING = 0.03;

using row_t = std::map<std::string, std::string>;

std::vector<row_t> read_plots(const std::string &path) {
  std::ifstream in(path);
  std::vector<std::string> names;
  std::vector<row_t> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::vector<std::string> cols;
    std::stringstream ss(line);
    for (std::string c; std::getline(ss, c, ',');) {
      cols.push_back(c);
    }
    if (names.empty()) {
      names = cols;
      continue;
    }
    row_t row;
    for (size_t i = 0; i < names.size() && i < cols.size(); i++) {
      row[names[i]] = cols[i];
    }
    rows.push_back(row);
  }
  return rows;
}

// Soil of one plot, K_i, K_r and tau_c from texture (WEPP chapter 7; very fine
// sand = 25 % of the sand as in the USDA code)
soil_t plot_soil(row_t &p) {
  auto v = [&](const char *name) { return std::stod(p[name]); };
  soil_t s{};
  s.porosity = 0.45;
  s.manning = v("rough");
  s.manning_soil = std::min(BARE_MANNING, s.manning);
  s.clay = v("clay") / 100.0;
  s.sand = v("sand") / 100.0;
  s.organic = 1.724 * v("corg") / 100.0;
  double vfs = std::min(0.4, 0.25 * s.sand);
  if (s.sand < 0.3) {
    s.erodibility_ki = 6054000.0 - 5513000.0 * std::max(0.1, s.clay);
    s.erodibility_kr = 0.0069 + 0.134 * std::exp(-20.0 * std::max(0.1, s.clay));
    s.critical_shear = 3.5;
  } else {
    s.erodibility_ki = 2728000.0 + 19210000.0 * vfs;
    s.erodibility_kr = 0.00197 + 0.03 * vfs +
                       0.03863 * std::exp(-184.0 * std::max(0.0035, s.organic));
    s.critical_shear = 2.67 + 6.5 * std::min(0.4, s.clay) - 5.8 * vfs;
  }
  double cover = v("cover") / 100.0;
  s.canopy_cover = cover;
  s.canopy_height = PLANT_HEIGHT;
  s.ground_cover = 0.0;
  s.field_capacity = FIELD_CAPACITY;
  s.roots_live = FULL_ROOTS * cover;
  s.roots_dead = DEAD_ROOTS;
  s.days_since_tillage = v("time_till");
  s.roughness = ROUGHNESS;
  prepare_soil(s);
  return s;
}

// Soil that leaves the plot [kg]
double simulate(row_t &p) {
  auto v = [&](const char *name) { return std::stod(p[name]); };
  soil_t soil = plot_soil(p);
  const int cols = 10, rows = 3;
  double dx = LENGTH / cols;
  config_t cfg{.cell_size = dx, .dt = 0.1, .rain_intensity = 0.0};
  Grid a(rows, cols + 1, Cell(0.0, -1.0, &soil));
  for (int r = 0; r < rows; r++) {
    for (int c = 0; c <= cols; c++) {
      double z = 10.0 - c * dx * v("slope") / 100.0;
      a(r, c) = Cell(z, z - 1.0, &soil, c == cols);
    }
  }
  Grid b = a;

  // Measured runoff: constant rate after the soil stopped taking all the rain
  double rain = v("rain_int") / 1000.0 / 60.0;
  double runoff_total = v("cum_runoff") / 1000.0 / AREA;
  double t_end = v("end_min") * 60.0;
  double rate = rain - v("end_inf") / 1000.0 / 60.0;
  rate = std::clamp(std::max(rate, runoff_total / t_end), 1e-9, rain);
  double t_start = std::max(0.0, t_end - runoff_total / rate);

  erosion_totals_t tot;
  double out = 0.0, soil_out = 0.0;
  for (double t = 0.0; t < t_end + 600.0; t += cfg.dt) {
    cfg.rain_intensity = t < t_end ? rain : 0.0;
    double excess = t >= t_start && t < t_end ? rate : 0.0;
    for (int r = 0; r < rows; r++) {
      for (int c = 0; c < cols; c++) {
        a(r, c).runoff_rate = excess;
        a(r, c).water_col_height += excess * cfg.dt;
      }
    }
    Cell::water_flow_step(a, b, &cfg);
    Cell::erosion_step(a, b, &cfg, tot);
    for (int r = 0; r < rows; r++) {
      b(r, cols).empty_drain(out, soil_out, &cfg);
    }
    std::swap(a, b);
  }
  return soil_out / (rows * cols * dx * dx) * WIDTH * LENGTH;
}

double median(std::vector<double> x) {
  if (x.empty()) {
    return 0.0;
  }
  std::sort(x.begin(), x.end());
  size_t n = x.size();
  return n % 2 ? x[n / 2] : 0.5 * (x[n / 2 - 1] + x[n / 2]);
}

struct group_t {
  std::vector<double> measured, model;
};

void print_group(const char *name, const group_t &g) {
  std::vector<double> ratio;
  double mean = 0.0, err = 0.0, spread = 0.0;
  int within2 = 0;
  size_t n = g.measured.size();
  for (double m : g.measured) {
    mean += m / n;
  }
  for (size_t i = 0; i < n; i++) {
    double q = g.model[i] / g.measured[i];
    ratio.push_back(q);
    within2 += q >= 0.5 && q <= 2.0;
    err += std::pow(g.model[i] - g.measured[i], 2);
    spread += std::pow(g.measured[i] - mean, 2);
  }
  std::printf("%-18s %4zu %10.2f %8.2f %12.2f %10.0f %% %8.2f\n", name, n,
              median(g.measured), median(g.model), median(ratio),
              100.0 * within2 / n, 1.0 - err / spread);
}

} // namespace

int main(int argc, char **) { // any argument: also list all plots
  std::vector<row_t> plots = read_plots("data/validation/plots.csv");
  if (plots.empty()) {
    std::fprintf(stderr, "data/validation/plots.csv not found\n");
    return 1;
  }
  group_t all, bare, some, dense;
  for (row_t &p : plots) {
    double measured = std::stod(p["tot_SS"]) / AREA * 10.0; // kg/m2 -> t/ha
    double model = simulate(p) / AREA * 10.0;
    double cover = std::stod(p["cover"]);
    group_t &g = cover < 10.0 ? bare : cover < 60.0 ? some : dense;
    for (group_t *x : {&all, &g}) {
      x->measured.push_back(measured);
      x->model.push_back(model);
    }
    if (argc > 1) {
      std::printf("%s,%g,%g,%g,%s,%g\n", p["crop"].c_str(), cover, measured,
                  model, p["rough"].c_str(), std::stod(p["time_till"]));
    }
  }
  std::printf("Soil loss [t/ha], middle value (median) of each group\n");
  std::printf("%-18s %4s %10s %8s %12s %12s %8s\n", "cover", "n", "measured",
              "model", "model/meas.", "within 2x", "NSE");
  print_group("under 10 %", bare);
  print_group("10 - 60 %", some);
  print_group("60 % and more", dense);
  print_group("all", all);
  return 0;
}
