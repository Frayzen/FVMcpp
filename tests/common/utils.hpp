#pragma once

#include "assembler/assembler.hpp"
#include "equation/ast/ast_function.hpp"
#include "equation/ast/ast_mesh.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_values.hpp"
#include "equation/pde/operators.hpp"
#include "equation/pde/pde.hpp"
#include "mesh/mesh.hpp"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <vector>

template <typename Generator>
LinearSystemMatrix assemble(Mesh &mesh, size_t unknownSize,
                            Generator generator) {
  MeshArithmetic system(mesh.dimension(), unknownSize, generator);
  return Assembler(system).assemble(mesh);
}

inline void checkMatrix(const LinearSystemMatrix &mat,
                        const std::vector<std::vector<double>> &expected) {
  const size_t n = expected.size();
  REQUIRE(mat.knowns.size() == n);
  auto dense = toDense(mat, n);
  for (size_t r = 0; r < n; r++) {
    REQUIRE(expected[r].size() == n);
    for (size_t c = 0; c < n; c++) {
      INFO("Matrix mismatch at (" << r << "," << c << ")");
      CHECK(dense(r, c) == Catch::Approx(expected[r][c]).margin(1e-10));
    }
  }
}

inline void checkKnowns(const LinearSystemMatrix &mat,
                        const std::vector<double> &expected,
                        double margin = 1e-12) {
  REQUIRE(mat.knowns.size() == expected.size());
  for (size_t i = 0; i < expected.size(); i++) {
    INFO("RHS mismatch at " << i);
    CHECK(mat.knowns(i) == Catch::Approx(expected[i]).margin(margin));
  }
}

inline void checkCoord(const Coord &coord,
                       const std::vector<double> &expected) {
  REQUIRE(coord.dimension == expected.size());
  for (size_t d = 0; d < expected.size(); d++)
    CHECK(coord[d] == Catch::Approx(expected[d]).margin(1e-12));
}

inline BoundFaceField zeroBoundary(Mesh &mesh) {
  return makeField(mesh, [](const BoundFaceRef &) { return scalar(0); });
}

// The boundary is a BoundFaceField (Dirichlet) or a Neumann
template <typename Boundary>
ASTPtr laplacian(const CellUnknown &u, const CellRef &j,
                 const Boundary &boundary) {
  return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); });
}
