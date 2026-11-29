#include "grid.hpp"

Grid::Grid(uint rows, uint cols, const Cell &default_cell)
    : rows(rows), cols(cols), cells(rows * cols, default_cell) {}

Cell &Grid::operator()(int r, int c) { return cells[r * cols + c]; }

uint Grid::get_rows() const { return rows; }
uint Grid::get_cols() const { return cols; }
