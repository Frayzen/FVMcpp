#pragma once
#include <cassert>
#include <iostream>
#include <ostream>

class Equation {
private:
  double *data_ptr;
  size_t
      amountCoefficient; // Total size of this specific equation's linear array

public:
  Equation(double *ptr, size_t amountCoeffs)
      : data_ptr(ptr), amountCoefficient(amountCoeffs) {
    assert(amountCoefficient != 0 && "An equation cannot be empty !");
  }

  size_t size() const { return amountCoefficient; }
  double *data() { return data_ptr; }
  const double *data() const { return data_ptr; }

  // --- Core Accessors ---

  double &self() { return data_ptr[1]; }
  const double &self() const { return data_ptr[1]; }

  double &constant() { return data_ptr[0]; }
  const double &constant() const { return data_ptr[0]; }

  // Access an arbitrary neighbor coefficient sequentially (0 to N-1)
  double &neighbor(size_t neighbor_idx) {
    assert((neighbor_idx + 2) < amountCoefficient);
    return data_ptr[2 + neighbor_idx];
  }
  const double &neighbor(size_t neighbor_idx) const {
    assert((neighbor_idx + 2) < amountCoefficient);
    return data_ptr[2 + neighbor_idx];
  }

  // Direct offset tracking accessor for flat mathematical loops
  double &operator[](size_t idx) {
    assert(idx < amountCoefficient);
    return data_ptr[idx];
  }
  const double &operator[](size_t idx) const {
    assert(idx < amountCoefficient);
    return data_ptr[idx];
  }

  void fill(double val) {
    for (size_t i = 0; i < amountCoefficient; i++)
      data_ptr[i] = val;
  }

  void multiplyContribute(const Equation &rhs, Equation &res) const {
    assert(rhs.amountCoefficient == amountCoefficient);
    auto lhsconst = constant();
    auto rhsconst = rhs.constant();
    for (size_t i = 1; i < amountCoefficient; i++) {
      assert(data_ptr[i] == 0 || rhs[i] == 0);
      res[i] += rhsconst * data_ptr[i] + lhsconst * rhs[i];
    }
    res.constant() += lhsconst * rhsconst;
  }
};

std::ostream &operator<<(std::ostream &os, Equation eq);
