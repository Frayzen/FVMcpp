#pragma once

#include "matrix/linsys_mat.hpp"
#include <vector>

struct Coeff {
  uint32_t row, col;
  double value;
};

inline LinearSystemMatrix makeSystem(const std::vector<Coeff> &coeffs,
                                     const std::vector<double> &knowns) {
  LinearSystemMatrix res(coeffs.size(), knowns.size());
  for (size_t i = 0; i < coeffs.size(); i++)
    res.setUnknown(i, coeffs[i].value, coeffs[i].row, coeffs[i].col);
  for (size_t i = 0; i < knowns.size(); i++)
    res.addKnown(i, knowns[i]);
  return res;
}
