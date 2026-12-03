#pragma once
#include "type.hpp"
#include <sys/types.h>

class Grid;

class Cell {
private:
  double height;           // Height above the sea level in meters
  double water_col_height; // Height of water column on the cell in meters
  double soil_saturation;  // Relative saturation of the soil in range 0-1 where
                           // 0 is dry soil
  double theta_initial;    // Volumetric water content when the storm started
                           // [-] = initial saturation * porosity (Green-Ampt)
  double infiltrated_total; // F: depth of water soaked in since the storm
                            // started [m] (Green-Ampt)
  double runoff_rate = 0.0; // Rain that did not soak in during this step [m/s]
  double sediment[CLASSES] = {}; // Soil in the water column, one value per kind
                                 // of piece [kg]
  double north_flow_rate;  // Flow rate on the north (top) of the cell, positive
                           // num indicates flow to the north ↑
  double east_flow_rate; // Flow rate on the east (right) of the cell, positive
                         // num indicates flow to the east ->
  double bedrock_height; // The height above sea level of the bedrock
  const soil_t *soil_type; // Type of soil of the cell (asphalt, grass etc.)
  bool is_drain;           // Drain cell: water and sediment flowing into it leave
                           // the model (counted by empty_drain, then removed).
                           // Gets no rain. Set from drain_cell.asc (1 = drain)

  /* Calculate new saturation of the soil and water column height for the cell
   * @param cfg - pointer to the configuration
   */
  void apply_infiltration(config_t &cfg);

  /* Calculates new flow
   * @param neighbour - pointer to neighbouring cell to calculate the flow
   * @param north - set to true, the neighbouring cell is above this cell, else
   * on the right
   * @param cfg - pointer to the configuration
   * @returns double value of the flow, store in north_flow_rate/east_flow_rate
   */
  double calculate_flow(Cell *neighbour, bool north, config_t *cfg);

  // Concentration of one kind of piece in the water [kg/m3]
  double concentration(int kind, config_t *cfg);

  // Erosion helpers (implemented in erosion.cpp)

  // Water flowing through a cell
  struct flow_t {
    double speed = 0.0; // [m/s]
    double depth = 0.0; // [m]
  };

  // Speed and depth of the water flowing through cell (row, col)
  static flow_t flow_through(Grid &curr_grid, Grid &next_grid, uint row,
                             uint col, const config_t *cfg);

  // Soil that fills the cell's water completely, for each kind of piece [kg]
  // @param tau - shear stress acting on the soil [Pa]
  void full_load(const flow_t &flow, double tau, const config_t *cfg,
                 double full[CLASSES]) const;

  // Soil of one kind that drops in this step [kg]
  double deposited_mass(int kind, double full_mass, const config_t *cfg) const;

  // Soil of all kinds together picked up by flowing water in this step [kg]
  double detached_mass(double full_total, double tau, const config_t *cfg) const;

  // Soil of one kind loosened by raindrops in this step [kg]
  // @param sin_slope - sine of the slope angle of the ground
  double rain_detached_mass(int kind, double sin_slope,
                            const config_t *cfg) const;

  // Soil above the bedrock [kg], more than this cannot be taken
  double soil_left(const config_t *cfg) const;

  // Moves soil of one kind from the ground into the water [kg],
  // negative = back down
  void move_to_water(int kind, double mass, const config_t *cfg);

  // Sine of the slope angle of the ground at cell (row, col)
  static double ground_sin_slope(Grid &grid, uint row, uint col,
                                 const config_t *cfg);

  /* Erosion and deposition in this one cell
   * @param flow - water flowing through the cell
   * @param sin_slope - sine of the slope angle of the ground
   * @param tot - totals, the cell adds its share
   */
  void erode_deposit(const flow_t &flow, double sin_slope, const config_t *cfg,
                     erosion_totals_t &tot);

public:
  // Constructor for the Cell, height, bedrock height and soil type must be
  // set when creating, others are 0. drain = true makes it a drain cell
  Cell(double initial_height, double initial_bedrock, const soil_t *type,
       bool drain = false);

  double get_water() const { return water_col_height; } // [m]

  double get_height() const { return height; } // terrain [m a.s.l.]

  // All soil in the water [kg]
  double get_sediment() const {
    double sum = 0.0;
    for (double mass : sediment) {
      sum += mass;
    }
    return sum;
  }

  double get_saturation() const { return soil_saturation; }

  bool is_drain_cell() const { return is_drain; }

  /* If this is a drain cell, adds its water [m3] and sediment [kg] to the
   * counters and empties it. Does nothing for normal cells
   */
  void empty_drain(double &water_out_m3, double &sediment_out_kg,
                   const config_t *cfg);

  /* Adds water that rained, calculates new saturation and accounts for water
   * absortion
   * @param cfg - pointer to the configuration
   */
  void rain_step(config_t &cfg);

  /* Sets the soil wetness at the start of a storm: saturation (0-1), the
   * Green-Ampt initial water content, and resets the infiltrated depth F to 0
   */
  void start_storm(double initial_saturation);

  double get_infiltrated() const { return infiltrated_total; }

  /* Computes the next state of the whole grid: copies every cell from
   * curr_grid to next_state_grid, then writes the new flows, water depth and
   * sediment into next_state_grid
   */
  static void water_flow_step(Grid &curr_grid, Grid &next_state_grid, config_t *cfg);

  /* Largest safe time step, Bates 2010 eq. 14: alpha * dx / wave speed, for the
   * fastest place on the grid. Our addition: the speed of the water itself is
   * added to the wave speed, because our slopes are steeper than in the paper
   * @returns time step [s], at most dt_max (reached when the grid is dry)
   */
  static double stable_dt(Grid &grid, const config_t *cfg, double alpha,
                          double dt_max);

  /* Water erodes and deposits soil in every cell (implemented in erosion.cpp).
   * Run after water_flow_step, before the grids are swapped. Changes cell
   * height and sediment in next_grid. Drain cells are skipped
   * @param curr_grid - state before the flow step (depths the flows came from)
   * @param next_grid - state after the flow step (new flows, water, sediment)
   */
  static void erosion_step(Grid &curr_grid, Grid &next_grid,
                           const config_t *cfg, erosion_totals_t &tot);
};
