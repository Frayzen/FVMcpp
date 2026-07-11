#pragma once
#include <cassert>
#include <iostream>
#include <ostream>

class Equation {
private:
  double *data_ptr;
  int total_components; // Total size of this specific equation's linear array

public:
  // Bind the equation to a specific segment of memory
  Equation(double *ptr, int components)
      : data_ptr(ptr), total_components(components) {
    assert(total_components >= 2 &&
           "An equation must at least hold a self-value and a constant!");
  }

  int size() const { return total_components; }
  double *data() { return data_ptr; }
  const double *data() const { return data_ptr; }

  // --- Core Accessors ---

  double &self() { return data_ptr[1]; }
  const double &self() const { return data_ptr[1]; }

  double &constant() { return data_ptr[0]; }
  const double &constant() const { return data_ptr[0]; }

  // Access an arbitrary neighbor coefficient sequentially (0 to N-1)
  double &neighbor(int neighbor_idx) {
    assert(neighbor_idx >= 0 && (neighbor_idx + 2) < total_components);
    return data_ptr[2 + neighbor_idx];
  }
  const double &neighbor(int neighbor_idx) const {
    assert(neighbor_idx >= 0 && (neighbor_idx + 2) < total_components);
    return data_ptr[2 + neighbor_idx];
  }

  // Direct offset tracking accessor for flat mathematical loops
  double &operator[](int idx) {
    assert(idx >= 0 && idx < total_components);
    return data_ptr[idx];
  }
  const double &operator[](int idx) const {
    assert(idx >= 0 && idx < total_components);
    return data_ptr[idx];
  }

  void multiplyContribute(const Equation &rhs, Equation &res) const {
    assert(rhs.total_components == total_components);
    auto lhsconst = constant();
    auto rhsconst = rhs.constant();
    for (int i = 1; i < total_components; i++) {
      assert(data_ptr[i] == 0 || rhs[i] == 0);
      res[i] += rhsconst * data_ptr[i] + lhsconst * rhs[i];
    }
    res.constant() += lhsconst * rhsconst;
  }
};

std::ostream &operator<<(std::ostream &os, Equation eq) {
  os << "Coeffs: [";
  for (int n = 0; n < eq.size() - 2; ++n) {
    os << "neighbour " << n << ":" << eq.neighbor(n) << ", ";
  }
  os << "self:" << eq.self() << ", const:" << eq.constant() << "]\n";

  return os;
}
