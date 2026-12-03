// Test 1 of Bates, Horritt & Fewtrell (2010): a wave spreads over a flat plain.
// The water depth at x = 0 is prescribed, the rest is calculated by
// Cell::water_flow_step and compared with the exact solution (eq. 15):
//   h(x, t) = [7/3 * n^2 * u^2 * (u t - x)]^(3/7)
// with u = 1 m/s, n = 0.03, t = 3600 s. (The paper prints the exponent as 7/3,
// but 3/7 follows from the equation and gives the 2.4 m seen in its Fig. 1.)
//
// Run with: make test

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>
// The test has to set water depths directly, which the model never does
#define private public
#include "../cell.hpp"
#undef private
#include "../grid.hpp"

namespace {

const double U = 1.0, N = 0.03, T = 3600.0, LENGTH = 5000.0;

double exact(double x, double t) {
  double a = 7.0 / 3.0 * N * N * U * U * (U * t - x);
  return a > 0.0 ? std::pow(a, 3.0 / 7.0) : 0.0;
}

struct result_t {
  double rmse;       // [m]
  double volume_pct; // volume error [%]
  double min_dt;     // [s]
};

// dir: 0 = flow to east, 1 = west, 2 = south, 3 = north
result_t run(double dx, int dir) {
  soil_t ground{};
  ground.porosity = 0.4;
  ground.manning = N;
  int cells = static_cast<int>(std::lround(LENGTH / dx)) + 1;
  bool horizontal = dir < 2;
  Grid cur(horizontal ? 1 : cells, horizontal ? cells : 1,
           Cell(0.0, -1.0, &ground));
  Grid next = cur;
  auto at = [&](Grid &g, int i) -> Cell & { // i = cells from the inflow
    int k = (dir == 0 || dir == 2) ? i : cells - 1 - i;
    return horizontal ? g(0, k) : g(k, 0);
  };
  config_t cfg{.cell_size = dx, .dt = 1.0, .rain_intensity = 0.0};

  double t = 0.0, min_dt = 1e9;
  while (t < T) {
    at(cur, 0).water_col_height = exact(0.0, t);
    // Eq. 14 with alpha = 0.7
    double h_max = 0.0;
    for (int i = 0; i < cells; i++) {
      h_max = std::max(h_max, at(cur, i).water_col_height);
    }
    double dt = h_max > 0.0 ? 0.7 * dx / std::sqrt(9.81 * h_max) : 60.0;
    dt = std::min(dt, 60.0);
    min_dt = std::min(min_dt, dt);
    cfg.dt = std::min(dt, T - t);
    Cell::water_flow_step(cur, next, &cfg);
    std::swap(cur, next);
    t += cfg.dt;
  }
  at(cur, 0).water_col_height = exact(0.0, T);

  double sum = 0.0, v = 0.0, v_exact = 0.0;
  for (int i = 0; i < cells; i++) {
    double h = at(cur, i).water_col_height, e = exact(i * dx, T);
    sum += (h - e) * (h - e);
    v += h;
    v_exact += e;
  }
  return {std::sqrt(sum / cells), 100.0 * (v - v_exact) / v_exact, min_dt};
}

} // namespace

int main() {
  // Paper, Table 2 (inertial model)
  struct paper_t { double dx, rmse, volume, min_dt; };
  const std::vector<paper_t> paper = {{5, 0.07, -2.37, 0.73},
      {10, 0.065, -2.25, 1.45}, {25, 0.05, -1.89, 3.62},
      {50, 0.03, -1.25, 7.25},  {100, 0.05, 0.25, 14.51},
      {200, 0.11, 2.95, 29.04}};
  bool ok = true;
  std::printf("Bates Test 1     error [m]      volume error [%%]   smallest step [s]\n");
  std::printf("cell [m]       ours  paper       ours  paper         ours  paper\n");
  for (const paper_t &p : paper) {
    result_t r = run(p.dx, 0);
    // at most 0.02 m worse than the paper, volume within 1.5 % of it
    bool good = std::isfinite(r.rmse) && r.rmse < p.rmse + 0.02 &&
                std::abs(r.volume_pct - p.volume) < 1.5;
    ok = ok && good;
    std::printf("%8.0f     %6.3f %6.3f     %6.2f %6.2f       %6.2f %6.2f  %s\n",
                p.dx, r.rmse, p.rmse, r.volume_pct, p.volume, r.min_dt,
                p.min_dt, good ? "OK" : "FAIL");
  }
  const char *names[4] = {"east", "west", "south", "north"};
  double first = run(50, 0).rmse;
  for (int dir = 1; dir < 4; dir++) {
    double e = run(50, dir).rmse;
    bool good = std::abs(e - first) < 1e-9;
    ok = ok && good;
    std::printf("flow to %-5s same as east: %s\n", names[dir], good ? "OK" : "FAIL");
  }
  std::printf("%s\n", ok ? "PASSED" : "FAILED");
  return ok ? 0 : 1;
}
