#include "linsys_mat.hpp"

Kokkos::View<double **> toDense(const LinearSystemMatrix &sys, size_t n) {
  Kokkos::View<double **> dense("dense", n, n);
  for (size_t i = 0; i < n; i++)
    for (size_t j = 0; j < n; j++)
      dense(i, j) = 0.0;

  for (size_t i = 0; i < sys.coeffs.size(); ++i)
    dense(sys.rows(i), sys.cols(i)) += sys.coeffs(i);

  return dense;
}
