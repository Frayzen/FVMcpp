#pragma once

#include "matrix/linsys_mat.hpp"
#include "utils/memory.hpp"

/*
 * Sparse matrix whose coefficients are grouped by row (compressed sparse row),
 * in the memory of the device. The ones of a row are at the positions
 * offsets(row),
 * ..., offsets(row + 1) - 1, by increasing column and without duplicates.
 */
struct CsrMatrix {
  DeviceView<size_t *> offsets;
  DeviceView<uint32_t *> cols;
  DeviceView<double *> values;

  size_t amountRows() const { return offsets.extent(0) - 1; }
};

// The coefficients that have the same row and column are added. Throws
// std::invalid_argument if one is out of the matrix.
CsrMatrix toCsr(const LinearSystemMatrix &sys);
