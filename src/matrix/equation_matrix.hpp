#pragma once
#include "equation.hpp"
#include <cassert>

class EquationsMatrix {
private:
  double *data_ptr;
  int comps_per_eq; // Number of components per equation (num_neighbors + 2)
  int total_eqs;    // 1 if CellCenter, num_neighbors if FaceCenter/Staggered

public:
  EquationsMatrix(double *ptr, int neighbors, int total_equations)
      : data_ptr(ptr), total_eqs(total_equations) {
    comps_per_eq = neighbors + 2;
  }

  int getComponentsPerEquation() const { return comps_per_eq; }
  int getTotalEquations() const { return total_eqs; }
  int totalStrideSize() const { return comps_per_eq * total_eqs; }

  Equation getEquation(int eq_idx) {
    assert(eq_idx >= 0 && eq_idx < total_eqs);
    return Equation(data_ptr + (eq_idx * comps_per_eq), comps_per_eq);
  }

  const Equation getEquation(int eq_idx) const {
    assert(eq_idx >= 0 && eq_idx < total_eqs);
    return Equation(const_cast<double *>(data_ptr) + (eq_idx * comps_per_eq),
                    comps_per_eq);
  }
};
