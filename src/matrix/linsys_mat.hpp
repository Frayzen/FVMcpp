#pragma once
#include "utils/memory.hpp"
#include <cassert>
#include <cstdint>
#include <iomanip>
#include <ostream>

class LinearSystemMatrix {
public:
  HostView<double *> knowns;
  HostView<double *> coeffs;
  HostView<uint32_t *> rows;
  HostView<uint32_t *> cols;

  LinearSystemMatrix(size_t nbCoeffInMat, size_t nbUnknowns)
      : knowns("knowns", nbUnknowns), coeffs("coeffs", nbCoeffInMat),
        rows("rows", nbCoeffInMat), cols("cols", nbCoeffInMat) {};

  LinearSystemMatrix(HostView<double *> knowns, HostView<double *> coeffs,
                     HostView<uint32_t *> rows, HostView<uint32_t *> cols)
      : knowns(knowns), coeffs(coeffs), rows(rows), cols(cols) {}

  void setUnknown(size_t id, double value, uint32_t row, uint32_t col) {
    assert(id < coeffs.size());
    assert(id < rows.size());
    assert(id < cols.size());
    coeffs(id) = value;
    rows(id) = row;
    cols(id) = col;
  }

  // A row can have several known terms (one per item of a sum for example), so
  // they are accumulated. The views are zero initialized.
  void addKnown(size_t id, double value) {
    assert(id < knowns.size());
    knowns(id) += value;
  }
};

HostView<double **> toDense(const LinearSystemMatrix &sys, size_t n);

inline std::ostream &operator<<(std::ostream &os,
                                const LinearSystemMatrix &mat) {
  os << "LinearSystemMatrix\n";
  os << "==================\n";
  uint32_t n = 0;
  for (size_t i = 0; i < mat.coeffs.size(); ++i)
    n = std::max(n, std::max(mat.rows(i), mat.cols(i)) + 1);
  HostView<double **> dense = toDense(mat, n);
  os << "\nDense matrix:\n";
  for (uint32_t i = 0; i < n; ++i) {
    for (uint32_t j = 0; j < n; ++j)
      os << std::setw(8) << dense(i, j);
    os << '\n';
  }
  os << "\nRight-hand side:\n";
  for (size_t i = 0; i < mat.knowns.size(); ++i)
    os << "  b[" << i << "] = " << mat.knowns(i) << '\n';

  return os;
}
