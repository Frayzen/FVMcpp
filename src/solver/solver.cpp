#include "solver.hpp"
#include <Kokkos_Core.hpp>

#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

using SparseMatrix = Eigen::SparseMatrix<double>;
using Triplet = Eigen::Triplet<double>;

Kokkos::View<double *> solve(const LinearSystemMatrix &sys) {

  auto nbUnknowns_ = sys.knowns.size();

  std::vector<Triplet> triplets;
  triplets.reserve(sys.coeffs.size());

  for (size_t i = 0; i < sys.coeffs.size(); ++i)
    triplets.emplace_back(sys.rows(i), sys.cols(i), sys.coeffs(i));

  SparseMatrix A(nbUnknowns_, nbUnknowns_);
  A.setFromTriplets(triplets.begin(), triplets.end());

  Eigen::VectorXd b(nbUnknowns_);
  for (size_t i = 0; i < nbUnknowns_; ++i)
    b(i) = sys.knowns(i);

  Eigen::SparseQR<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>>
      solver;
  solver.compute(A);

  if (solver.info() != Eigen::Success)
    throw std::runtime_error("Matrix factorization failed.");

  Eigen::VectorXd x = solver.solve(b);
  if (solver.info() != Eigen::Success)
    throw std::runtime_error("Linear solve failed.");
  auto res = Kokkos::View<double *>(x.data(), x.size());
  auto view = Kokkos::View<double *>("solution", x.size());
  Kokkos::deep_copy(view, res);
  return view;
}
