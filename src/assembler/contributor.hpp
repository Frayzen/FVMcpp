#pragma once

#include "matrix/linsys_mat.hpp"

class Contributor {
  LinearSystemMatrix &mat;
  size_t offset;
  size_t previousContributions;

public:
  Contributor(LinearSystemMatrix &mat, size_t offset)
      : mat(mat), offset(offset), previousContributions(0) {}

  void contribute();
};
