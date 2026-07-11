#pragma once
#include "equation_matrix.hpp"
#include "rpn_node.hpp"
#include <cassert>

class MatrixView {
private:
  double *data_ptr;
  int rows;
  int cols;
  int num_neighbors;
  int eqs_per_matrix; // 1 if CellCenter, num_neighbors if FaceCenter
  int stride_per_eq_matrix;

public:
  MatrixView(double *ptr, int r, int c, int neighbors, FVMLocation location)
      : data_ptr(ptr), rows(r), cols(c), num_neighbors(neighbors) {

    eqs_per_matrix = (location == FVMLocation::CellCenter) ? 1 : neighbors;
    stride_per_eq_matrix = (neighbors + 2) * eqs_per_matrix;
  }

  int getRows() const { return rows; }
  int getCols() const { return cols; }
  int spatialSize() const { return rows * cols; }
  double *data() const { return data_ptr; }
  int getEquationsPerMatrix() const { return eqs_per_matrix; }

  size_t requiredAllocationSize() const {
    return static_cast<size_t>(rows * cols * stride_per_eq_matrix);
  }

  EquationsMatrix cellEquations(int row, int col) {
    assert(row >= 0 && row < rows);
    assert(col >= 0 && col < cols);
    int linear_idx = row * cols + col;
    return EquationsMatrix(data_ptr + (linear_idx * stride_per_eq_matrix),
                           num_neighbors, eqs_per_matrix);
  }

  int getNumNeighbors() const { return num_neighbors; }

  const EquationsMatrix cellEquations(int row, int col) const {
    assert(row >= 0 && row < rows);
    assert(col >= 0 && col < cols);
    int linear_idx = row * cols + col;
    return EquationsMatrix(const_cast<double *>(data_ptr) +
                               (linear_idx * stride_per_eq_matrix),
                           num_neighbors, eqs_per_matrix);
  }

  // --- Algebraic Vector Operations ---
  void add(const MatrixView &other) {
    assert(rows == other.rows && cols == other.cols &&
           eqs_per_matrix == other.eqs_per_matrix);
    size_t total_elements = requiredAllocationSize();
    for (size_t i = 0; i < total_elements; ++i)
      data_ptr[i] += other.data_ptr[i];
  }

  void sub(const MatrixView &other) {
    assert(rows == other.rows && cols == other.cols &&
           eqs_per_matrix == other.eqs_per_matrix);
    size_t total_elements = requiredAllocationSize();
    for (size_t i = 0; i < total_elements; ++i)
      data_ptr[i] -= other.data_ptr[i];
  }

  void fill(double value) {
    size_t total_elements = requiredAllocationSize();
    for (size_t i = 0; i < total_elements; ++i)
      data_ptr[i] = value;
  }

  bool overlapsWith(const MatrixView &other) const {
    return other.data_ptr < (data_ptr + requiredAllocationSize()) &&
           other.data_ptr > data_ptr;
  }
};
