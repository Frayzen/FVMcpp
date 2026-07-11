#pragma once
#include "matrix/matrix_view.hpp"

inline void printLocalSystem(const MatrixView &final_view) {
  for (int i = 0; i < final_view.getRows(); ++i) {
    for (int j = 0; j < final_view.getCols(); ++j) {
      std::cout << "  Matrix Element (" << i << ", " << j << "):\n";
      EquationsMatrix eq_mat = final_view.cellEquations(i, j);
      for (int e = 0; e < eq_mat.getTotalEquations(); ++e) {
        Equation eq = eq_mat.getEquation(e);
        if (eq_mat.getTotalEquations() == 1) {
          std::cout << "    [Single CellCenter Eq]: ";
        } else {
          std::cout << "    [Eq for Neighbor " << e << "]: ";
        }

        std::cout << "Coeffs: [";
        for (int n = 0; n < final_view.getNumNeighbors(); ++n) {
          std::cout << "neighbour " << n << ":" << eq.neighbor(n) << ", ";
        }
        std::cout << "self:" << eq.self() << ", const:" << eq.constant()
                  << "]\n";
      }
    }
  }
}
