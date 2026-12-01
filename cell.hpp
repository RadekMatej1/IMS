#pragma once
#include "type.hpp"
#include <iostream>

class Grid;

class Cell {
private:
  double height;           // Height above the sea level in meters
  double water_col_height; // Height of water column on the cell in meters
  double soil_saturation;  // Relative saturation of the soil in range 0-1 where
                           // 0 is dry soil
  double sediment_mass;    // Mass of the sediment in the water column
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

  double concentration(config_t *cfg);

public:
  // Constructor for the Cell, height, bedrock height and granularity must be
  // set when creating, others are 0
  Cell(double initial_height, double initial_bedrock, const soil_t *type);

  void get_water_col() { std::cout << water_col_height << "\n"; }

  /* Adds water that rained, calculates new saturation and accounts for water
   * absortion
   * @param cfg - pointer to the configuration
   */
  void rain_step(config_t &cfg);
  
  void set_soil_saturation(double saturation);

  double get_saturation();

  static void water_flow_step(Grid &curr_grid, Grid &next_state_grid, config_t *cfg);
};
