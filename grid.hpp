#pragma once
#include <vector>
#include <sys/types.h>
#include "cell.hpp"

class Grid {
private:
  uint rows;
  uint cols;
  std::vector<Cell> cells;

public:
  Grid(uint rows, uint cols, const Cell &default_cell);

  Cell &operator()(int r, int c);

  uint get_rows() const;
  uint get_cols() const;
};


