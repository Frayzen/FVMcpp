#pragma once
#include "equation_matrix.hpp"
#include "pde/rpn_node.hpp"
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

  size_t getNumNeighbors() const { return num_neighbors; }

  const EquationsMatrix cellEquations(int row, int col) const {
    assert(row >= 0 && row < rows);
    assert(col >= 0 && col < cols);
    int linear_idx = row * cols + col;
    return EquationsMatrix(const_cast<double *>(data_ptr) +
                               (linear_idx * stride_per_eq_matrix),
                           num_neighbors, eqs_per_matrix);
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

inline std::ostream &operator<<(std::ostream &os,
                                const MatrixView &final_view) {
  for (int i = 0; i < final_view.getRows(); ++i) {
    for (int j = 0; j < final_view.getCols(); ++j) {
      os << "  Matrix Element (" << i << ", " << j << "):\n";
      EquationsMatrix eq_mat = final_view.cellEquations(i, j);
      for (int e = 0; e < eq_mat.getTotalEquations(); ++e) {
        Equation eq = eq_mat.getEquation(e);
        if (eq_mat.getTotalEquations() == 1) {
          os << "    [Single CellCenter Eq]: ";
        } else {
          os << "    [Eq for Neighbor " << e << "]: ";
        }

        os << eq << std::endl;
      }
    }
  }
  return os;
}
