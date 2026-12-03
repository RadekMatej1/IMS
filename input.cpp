#include "input.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {

[[noreturn]] void fail(const std::string &path, int line,
                       const std::string &msg) {
  std::string where = path;
  if (line > 0) {
    where += ":" + std::to_string(line);
  }
  throw std::runtime_error(where + ": " + msg);
}

std::ifstream open_file(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    fail(path, 0, "cannot open file");
  }
  return in;
}

std::string trim(const std::string &s) {
  size_t a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) {
    return "";
  }
  size_t b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char ch) { return std::tolower(ch); });
  return s;
}

// Removes a '#' comment and surrounding spaces
std::string strip_comment(const std::string &line) {
  return trim(line.substr(0, line.find('#')));
}

// Whole string must be a number, otherwise error
double to_number(const std::string &text, const std::string &path, int line) {
  std::string t = trim(text);
  try {
    size_t used = 0;
    double v = std::stod(t, &used);
    if (used == t.size()) {
      return v;
    }
  } catch (const std::exception &) {
  }
  fail(path, line, "'" + t + "' is not a number");
}

std::vector<std::string> split_csv(const std::string &line) {
  std::vector<std::string> out;
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, ',')) {
    out.push_back(trim(item));
  }
  return out;
}

/* Reads a CSV with a header row. Blank lines and lines starting with '#' are
 * skipped. Returns the header and the data rows (with their line numbers)
 */
struct csv_t {
  std::vector<std::string> header;
  std::vector<std::vector<std::string>> rows;
  std::vector<int> line_no;

  size_t column(const std::string &name, const std::string &path) const {
    for (size_t i = 0; i < header.size(); i++) {
      if (lower(header[i]) == lower(name)) {
        return i;
      }
    }
    fail(path, 0, "missing column '" + name + "'");
  }
};

csv_t read_csv(const std::string &path) {
  std::ifstream in = open_file(path);
  csv_t csv;
  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    n++;
    std::string t = trim(line);
    if (t.empty() || t[0] == '#') {
      continue;
    }
    std::vector<std::string> cells = split_csv(t);
    if (csv.header.empty()) {
      csv.header = cells;
      continue;
    }
    if (cells.size() != csv.header.size()) {
      fail(path, n,
           "expected " + std::to_string(csv.header.size()) + " columns, got " +
               std::to_string(cells.size()));
    }
    csv.rows.push_back(cells);
    csv.line_no.push_back(n);
  }
  if (csv.header.empty()) {
    fail(path, 0, "file is empty");
  }
  return csv;
}

// Checks that a raster has the same size and cell size as the DEM
void check_same_grid(const raster_t &r, const raster_t &dem,
                     const std::string &path) {
  if (r.rows != dem.rows || r.cols != dem.cols) {
    fail(path, 0,
         "grid is " + std::to_string(r.cols) + " x " + std::to_string(r.rows) +
             ", dem.asc is " + std::to_string(dem.cols) + " x " +
             std::to_string(dem.rows));
  }
  if (std::abs(r.cell_size - dem.cell_size) > 1e-9) {
    fail(path, 0, "cellsize differs from dem.asc");
  }
}

} // namespace

raster_t read_asc(const std::string &path) {
  std::ifstream in = open_file(path);
  raster_t r;
  bool have_rows = false, have_cols = false, have_size = false;
  bool center = false; // position given as xllcenter/yllcenter

  // Header: "key value" pairs until the first number
  std::string word;
  while (in >> word) {
    if (!std::isalpha(static_cast<unsigned char>(word[0]))) {
      break; // first data value
    }
    std::string key = lower(word);
    double value;
    if (!(in >> value)) {
      fail(path, 0, "header key '" + word + "' has no number");
    }
    if (key == "ncols") {
      r.cols = static_cast<uint>(value);
      have_cols = true;
    } else if (key == "nrows") {
      r.rows = static_cast<uint>(value);
      have_rows = true;
    } else if (key == "cellsize") {
      r.cell_size = value;
      have_size = true;
    } else if (key == "nodata_value") {
      r.nodata = value;
    } else if (key == "xllcorner" || key == "xllcenter") {
      r.xll = value;
      center = center || key == "xllcenter";
    } else if (key == "yllcorner" || key == "yllcenter") {
      r.yll = value;
      center = center || key == "yllcenter";
    }
  }
  if (!have_rows || !have_cols || !have_size) {
    fail(path, 0, "header must contain ncols, nrows and cellsize");
  }
  if (r.rows == 0 || r.cols == 0 || r.cell_size <= 0.0) {
    fail(path, 0, "ncols, nrows and cellsize must be > 0");
  }
  if (center) { // store the corner: half a cell left of / below the centre
    r.xll -= 0.5 * r.cell_size;
    r.yll -= 0.5 * r.cell_size;
  }

  // Data: word already holds the first value
  size_t expected = static_cast<size_t>(r.rows) * r.cols;
  r.values.reserve(expected);
  if (!word.empty() && !std::isalpha(static_cast<unsigned char>(word[0]))) {
    r.values.push_back(to_number(word, path, 0));
  }
  double v;
  while (r.values.size() < expected && in >> v) {
    r.values.push_back(v);
  }
  if (r.values.size() != expected) {
    fail(path, 0,
         "expected " + std::to_string(expected) + " values, found " +
             std::to_string(r.values.size()));
  }
  if (in >> word) {
    fail(path, 0, "more values than ncols * nrows");
  }
  return r;
}

void write_asc(const std::string &path, const raster_t &raster) {
  std::ofstream out(path);
  if (!out) {
    fail(path, 0, "cannot write file");
  }
  out.precision(10);
  out << "ncols " << raster.cols << "\n"
      << "nrows " << raster.rows << "\n"
      << "xllcorner " << raster.xll << "\n"
      << "yllcorner " << raster.yll << "\n"
      << "cellsize " << raster.cell_size << "\n"
      << "NODATA_value " << raster.nodata << "\n";
  for (uint r = 0; r < raster.rows; r++) {
    for (uint c = 0; c < raster.cols; c++) {
      out << (c > 0 ? " " : "") << raster.at(r, c);
    }
    out << "\n";
  }
}

std::map<int, soil_t> read_soils(const std::string &path) {
  csv_t csv = read_csv(path);
  size_t c_id = csv.column("id", path);
  size_t c_por = csv.column("porosity", path);
  size_t c_n = csv.column("manning", path);
  size_t c_ks = csv.column("K_s", path);
  size_t c_psi = csv.column("suction_psi", path);
  size_t c_tau = csv.column("critical_shear", path);
  size_t c_kr = csv.column("erodibility_kr", path);
  size_t c_ns = csv.column("manning_soil", path);
  size_t c_ki = csv.column("erodibility_ki", path);
  size_t c_cc = csv.column("canopy_cover", path);
  size_t c_ch = csv.column("canopy_height", path);
  size_t c_gc = csv.column("ground_cover", path);
  size_t c_clay = csv.column("clay", path);
  size_t c_sand = csv.column("sand", path);
  size_t c_org = csv.column("organic", path);
  size_t c_fc = csv.column("field_capacity", path);
  size_t c_rl = csv.column("roots_live", path);
  size_t c_rd = csv.column("roots_dead", path);
  size_t c_days = csv.column("days_since_tillage", path);
  size_t c_rr = csv.column("roughness", path);

  std::map<int, soil_t> soils;
  for (size_t i = 0; i < csv.rows.size(); i++) {
    const auto &row = csv.rows[i];
    int line = csv.line_no[i];
    auto num = [&](size_t col) { return to_number(row[col], path, line); };

    int id = static_cast<int>(num(c_id));
    soil_t s{num(c_por), num(c_n),   num(c_ks),
             num(c_psi), num(c_tau), num(c_kr),   num(c_ns),
             num(c_ki),  num(c_cc),  num(c_ch),   num(c_gc),
             num(c_clay), num(c_sand), num(c_org), num(c_fc),
             num(c_rl),  num(c_rd),  num(c_days), num(c_rr)};
    if (s.porosity < 0.0 || s.porosity >= 1.0) {
      fail(path, line, "porosity must be in [0, 1)");
    }
    if (s.manning <= 0.0) {
      fail(path, line, "manning must be > 0");
    }
    if (s.manning_soil <= 0.0 || s.manning_soil > s.manning) {
      fail(path, line, "manning_soil must be > 0 and not above manning");
    }
    if (s.K_s < 0.0 || s.suction_psi < 0.0 ||
        s.critical_shear < 0.0 || s.erodibility_kr < 0.0 ||
        s.erodibility_ki < 0.0 || s.canopy_height < 0.0) {
      fail(path, line, "values must not be negative");
    }
    if (s.canopy_cover < 0.0 || s.canopy_cover > 1.0 || s.ground_cover < 0.0 ||
        s.ground_cover > 1.0) {
      fail(path, line, "canopy_cover and ground_cover must be in [0, 1]");
    }
    if (s.clay < 0.0 || s.sand < 0.0 || s.clay + s.sand > 1.0) {
      fail(path, line, "clay and sand must be >= 0 and together at most 1");
    }
    if (s.organic < 0.0 || s.organic > 1.0 || s.field_capacity < 0.0 ||
        s.field_capacity > 1.0) {
      fail(path, line, "organic and field_capacity must be in [0, 1]");
    }
    if (s.roots_live < 0.0 || s.roots_dead < 0.0 || s.days_since_tillage < 0.0 ||
        s.roughness < 0.0) {
      fail(path, line, "roots, days_since_tillage and roughness must not be negative");
    }
    prepare_soil(s);
    if (!soils.emplace(id, s).second) {
      fail(path, line, "id " + std::to_string(id) + " is listed twice");
    }
  }
  if (soils.empty()) {
    fail(path, 0, "no soils listed");
  }
  return soils;
}

double storm_t::intensity_at(double t) const {
  for (size_t i = 0; i < t_start_s.size(); i++) {
    if (t >= t_start_s[i] && t < t_end_s[i]) {
      return intensity_m_s[i];
    }
  }
  return 0.0;
}

double storm_t::end_s() const {
  return t_end_s.empty() ? 0.0 : t_end_s.back();
}

double storm_t::next_change(double t) const {
  double next = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < t_start_s.size(); i++) {
    if (t_start_s[i] > t) {
      next = std::min(next, t_start_s[i]);
    }
    if (t_end_s[i] > t) {
      next = std::min(next, t_end_s[i]);
    }
  }
  return next;
}

double storm_t::total_mm() const {
  double sum = 0.0;
  for (size_t i = 0; i < t_start_s.size(); i++) {
    sum += intensity_m_s[i] * (t_end_s[i] - t_start_s[i]);
  }
  return sum * 1000.0;
}

storm_t read_storm(const std::string &path) {
  csv_t csv = read_csv(path);
  size_t c_start = csv.column("t_start_min", path);
  size_t c_end = csv.column("t_end_min", path);
  size_t c_int = csv.column("intensity_mm_h", path);

  storm_t storm;
  storm.name = path;
  for (size_t i = 0; i < csv.rows.size(); i++) {
    int line = csv.line_no[i];
    double start = to_number(csv.rows[i][c_start], path, line);
    double end = to_number(csv.rows[i][c_end], path, line);
    double mm_h = to_number(csv.rows[i][c_int], path, line);
    if (start < 0.0 || end <= start) {
      fail(path, line, "need 0 <= t_start_min < t_end_min");
    }
    if (!storm.t_end_s.empty() && start * 60.0 < storm.t_end_s.back()) {
      fail(path, line, "interval starts before the previous one ends");
    }
    if (mm_h < 0.0) {
      fail(path, line, "intensity must not be negative");
    }
    storm.t_start_s.push_back(start * 60.0);
    storm.t_end_s.push_back(end * 60.0);
    storm.intensity_m_s.push_back(mm_h / 3.6e6); // mm/h -> m/s
  }
  if (storm.t_start_s.empty()) {
    fail(path, 0, "no rain intervals");
  }
  return storm;
}

settings_t read_settings(const std::string &path) {
  std::ifstream in = open_file(path);
  settings_t s;
  s.name = path;
  std::map<std::string, double *> keys = {
      {"alpha", &s.alpha},
      {"dt_max_s", &s.dt_max_s},
      {"output_every_min", &s.output_every_min},
      {"after_storm_min", &s.after_storm_min},
      {"initial_saturation", &s.initial_saturation},
      {"h_min", &s.h_min},
      {"erosion", &s.erosion},
  };

  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    n++;
    std::string t = strip_comment(line);
    if (t.empty()) {
      continue;
    }
    size_t eq = t.find('=');
    if (eq == std::string::npos) {
      fail(path, n, "expected 'key = value'");
    }
    std::string key = lower(trim(t.substr(0, eq)));
    auto it = keys.find(key);
    if (it == keys.end()) {
      fail(path, n, "unknown key '" + key + "'");
    }
    *it->second = to_number(t.substr(eq + 1), path, n);
  }

  if (s.alpha <= 0.0 || s.alpha > 1.0) {
    fail(path, 0, "alpha must be > 0 and at most 1 (Bates uses 0.2 to 0.7)");
  }
  if (s.dt_max_s <= 0.0 || s.output_every_min <= 0.0 ||
      s.after_storm_min < 0.0) {
    fail(path, 0,
         "dt_max_s and output_every_min must be > 0, after_storm_min >= 0");
  }
  if (s.initial_saturation < 0.0 || s.initial_saturation > 1.0) {
    fail(path, 0, "initial_saturation must be in [0, 1]");
  }
  if (s.erosion != 0.0 && s.erosion != 1.0) {
    fail(path, 0, "erosion must be 0 or 1");
  }
  return s;
}

namespace {

/* Asphalt has no soil of its own (K_i = 0), but mud flows over it. It gets the
 * average texture of the rest of the field, which decides how the mud moves
 */
void give_soil_to_hard_surfaces(field_t &f) {
  double clay = 0.0, sand = 0.0;
  long n = 0;
  for (double id : f.soil.values) {
    const soil_t &s = f.soils.at(static_cast<int>(id));
    if (s.erodibility_ki > 0.0) {
      clay += s.clay;
      sand += s.sand;
      n++;
    }
  }
  for (auto &[id, s] : f.soils) {
    if (s.erodibility_ki <= 0.0 && n > 0) {
      s.clay = clay / n;
      s.sand = sand / n;
      prepare_soil(s);
    }
  }
}

} // namespace

field_t read_field(const std::string &dir) {
  std::string d = dir;
  if (!d.empty() && d.back() != '/') {
    d += '/';
  }
  field_t f;
  f.name = dir;
  f.dem = read_asc(d + "dem.asc");
  f.soil = read_asc(d + "soil.asc");
  f.soil_depth = read_asc(d + "soil_depth.asc");
  // drain_cell.asc is optional: edge cells are drains anyway (build_grid),
  // the file only adds inner drains (ditches, land outside the field)
  bool has_drain_file = std::ifstream(d + "drain_cell.asc").good();
  if (has_drain_file) {
    f.drain = read_asc(d + "drain_cell.asc");
  }
  f.soils = read_soils(d + "soils.csv");

  check_same_grid(f.soil, f.dem, d + "soil.asc");
  check_same_grid(f.soil_depth, f.dem, d + "soil_depth.asc");
  if (has_drain_file) {
    check_same_grid(f.drain, f.dem, d + "drain_cell.asc");
  }

  for (uint r = 0; r < f.dem.rows; r++) {
    for (uint c = 0; c < f.dem.cols; c++) {
      std::string cell =
          " at row " + std::to_string(r) + ", col " + std::to_string(c);
      if (f.dem.at(r, c) == f.dem.nodata) {
        fail(d + "dem.asc", 0, "NODATA" + cell);
      }
      double id = f.soil.at(r, c);
      if (id != std::floor(id) || !f.soils.count(static_cast<int>(id))) {
        std::ostringstream id_text;
        id_text << id;
        fail(d + "soil.asc", 0,
             "id " + id_text.str() + cell + " is not in soils.csv");
      }
      if (f.soil_depth.at(r, c) < 0.0 ||
          f.soil_depth.at(r, c) == f.soil_depth.nodata) {
        fail(d + "soil_depth.asc", 0, "negative or NODATA depth" + cell);
      }
      double dr = has_drain_file ? f.drain.at(r, c) : 0.0;
      if (dr != 0.0 && dr != 1.0) {
        fail(d + "drain_cell.asc", 0, "value must be 0 or 1" + cell);
      }
    }
  }
  give_soil_to_hard_surfaces(f);
  return f;
}

Grid build_grid(const field_t &field, double initial_saturation) {
  const soil_t *any_soil = &field.soils.begin()->second;
  Grid grid(field.dem.rows, field.dem.cols, Cell(0.0, 0.0, any_soil));
  for (uint r = 0; r < field.dem.rows; r++) {
    for (uint c = 0; c < field.dem.cols; c++) {
      double z = field.dem.at(r, c);
      double bedrock = z - field.soil_depth.at(r, c);
      const soil_t *soil =
          &field.soils.at(static_cast<int>(field.soil.at(r, c)));
      // Every edge cell is a drain: water reaching the edge of the map
      // leaves, wherever the terrain sends it. Inner drains come from the file
      bool edge = r == 0 || c == 0 || r == field.dem.rows - 1 ||
                  c == field.dem.cols - 1;
      bool from_file = !field.drain.values.empty() && field.drain.at(r, c) == 1.0;
      bool drain = edge || from_file;
      grid(r, c) = Cell(z, bedrock, soil, drain);
      grid(r, c).start_storm(initial_saturation);
    }
  }
  return grid;
}
