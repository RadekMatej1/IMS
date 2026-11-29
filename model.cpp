#include <unordered_map>
#include <string>
#include "type.h"
#include "cell.h"
#include "grid.h"

int main() {
    config_t cfg{.cell_size = 1.0, .dt = 0.05, .rain_intensity = 2.78e-6};

    std::unordered_map<std::string, soil_t> soils;
    soils["grass"] = {0.45, 0.030, 0.0001, 1.0e-5, 0.15, 1.5, 0.005};

    Cell default_tile(100.0, 95.0, &soils.at("grass"));
    Grid current(200, 200, default_tile);
    Grid next = current;

    return 0;
}
