#include "solver.hpp"
#include "kmock/copy.hpp"
#include "kmock/view.hpp"
#include "mesh/mesh_items/per_item_array.hpp"

#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

using SparseMatrix = Eigen::SparseMatrix<double>;
using Triplet = Eigen::Triplet<double>;

CellArray<double> solve(const LinearSystemMatrix &sys) {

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
  auto amountUnknownPerCell = sys.amountUnknownPerCell;
  auto res = Kokkos::View<double **>(
      x.data(), nbUnknowns_ / amountUnknownPerCell, amountUnknownPerCell);
  auto view = Kokkos::View<double **>(nbUnknowns_ / amountUnknownPerCell,
                                      amountUnknownPerCell);
  Kokkos::copy(view, res);
  return CellArray<double>(view);
}
