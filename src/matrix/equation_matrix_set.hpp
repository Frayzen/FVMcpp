#pragma once
#include "equation_matrix.hpp"
#include <cassert>

class EquationMatrixSet {
private:
  /*
   * There is amountMatrix matrices stored in data_ptr (one matrix per mesh
   * item, usually). Each matrix is of size (rows x cols) cells. Each cell
   * contains an equation of equationCoeffs coefficients.
   */
  double *data_ptr;
  size_t _rows;
  size_t _cols;
  size_t equationCoeffs;
  size_t amountMatrix;

public:
  EquationMatrixSet(double *ptr, size_t r, size_t c, size_t equationCoeffs,
                    size_t amountMatrix)
      : data_ptr(ptr), _rows(r), _cols(c), equationCoeffs(equationCoeffs),
        amountMatrix(amountMatrix) {}

  size_t amountCoeffs() const { return equationCoeffs; }
  size_t rows() const { return _rows; }
  size_t cols() const { return _cols; }
  size_t spatialSize() const { return _rows * _cols; }
  double *data() const { return data_ptr; }

  size_t size() const { return amountMatrix; }

  size_t requiredAllocationSize() const {
    return _rows * _cols * equationCoeffs * amountMatrix;
  }

  EquationMatrix operator[](size_t matId) {
    assert(matId < amountMatrix);
    size_t matrixStride = _rows * _cols * equationCoeffs;
    return EquationMatrix(data_ptr + (matId * matrixStride), _rows, _cols,
                          equationCoeffs);
  }

  EquationMatrix operator[](size_t matId) const {
    assert(matId < amountMatrix);
    size_t matrixStride = _rows * _cols * equationCoeffs;
    return EquationMatrix(data_ptr + (matId * matrixStride), _rows, _cols,
                          equationCoeffs);
  }

  bool overlapsWith(const EquationMatrixSet &other) const {
    return other.data_ptr < (data_ptr + requiredAllocationSize()) &&
           other.data_ptr > data_ptr;
  }

  friend std::ostream &operator<<(std::ostream &os,
                                  const EquationMatrixSet &matrixSet);
};

inline std::ostream &operator<<(std::ostream &os,
                                const EquationMatrixSet &matrixSet) {
  std::cout << "----------- Matrix Set (" << matrixSet.data_ptr
            << ") -----------" << std::endl;
  for (size_t i = 0; i < matrixSet.size(); i++) {
    auto mat = matrixSet[i];
    std::cout << "MATRIX [" << i << "] (SIZE " << mat.rows() << "x"
              << mat.cols() << ")\n"
              << mat << std::endl;
  }
  return os;
}
