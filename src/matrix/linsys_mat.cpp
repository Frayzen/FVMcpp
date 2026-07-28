#include "linsys_mat.hpp"

std::vector<std::vector<double>> toDense(const LinearSystemMatrix &sys,
                                         size_t n) {
  std::vector<std::vector<double>> dense(n, std::vector<double>(n, 0.0));

  auto coeffs = sys.getCoeffs();
  auto rows = sys.getRows();
  auto cols = sys.getCols();

  for (size_t i = 0; i < coeffs.size(); ++i) {
    dense[rows[i]][cols[i]] += coeffs[i];
  }

  return dense;
}
