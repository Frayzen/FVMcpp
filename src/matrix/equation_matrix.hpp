#pragma once
#include "equation.hpp"
#include <cassert>
#include <iomanip>

class EquationMatrix {
private:
  double *dataPtr;
  size_t _rows;
  size_t _cols;
  size_t equationCoeffs;

public:
  size_t rows() const { return _rows; }

  size_t cols() const { return _cols; }

  EquationMatrix(double *ptr, size_t rows, size_t cols, size_t equationCoeffs)
      : dataPtr(ptr), _rows(rows), _cols(cols), equationCoeffs(equationCoeffs) {
  }

  Equation operator()(size_t row, size_t col) {
    assert(row < _rows);
    assert(col < _cols);
    size_t eqStride = equationCoeffs;
    size_t eqId = row * _cols + col;
    return Equation(dataPtr + (eqId * eqStride), equationCoeffs);
  }

  const Equation operator()(size_t row, size_t col) const {
    assert(row < _rows);
    assert(col < _cols);
    size_t eqStride = equationCoeffs;
    size_t eqId = row * _cols + col;
    return Equation(dataPtr + (eqId * eqStride), equationCoeffs);
  }

  void copy(EquationMatrix &other) const {
    size_t dataSize = _cols * _rows * equationCoeffs;
    for (size_t i = 0; i < dataSize; i++)
      other.dataPtr[i] = dataPtr[i];
  }

  EquationMatrix &operator*=(double factor) {
    size_t dataSize = _cols * _rows * equationCoeffs;
    for (size_t i = 0; i < dataSize; i++)
      dataPtr[i] *= factor;
    return (*this);
  }
};

inline std::ostream &operator<<(std::ostream &os, const EquationMatrix &mat) {
  for (size_t i = 0; i < mat.rows(); i++) {
    for (size_t j = 0; j < mat.cols(); j++) {
      os << std::setw(8) << mat(i, j);
    }
    os << "\n";
  }
  return os;
}
