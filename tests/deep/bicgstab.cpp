#include "solver/bicgstab.hpp"
#include "assembler/assembler.hpp"
#include "equation/pde/operators.hpp"
#include "solver/csr_matrix.hpp"
#include "solver/solver.hpp"
#include "system_utils.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <numbers>
#include <random>

using Catch::Matchers::WithinAbs;

TEST_CASE("BiCGStab on a system too large for the direct solver", "[solver]") {
  constexpr double pi = std::numbers::pi;
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {100, 100});
  BoundFaceField boundary = makeField(mesh, [](const BoundFaceRef &b) {
    return sin(pi * position(b, 0)) * position(b, 1);
  });
  MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
    return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); });
  });
  const auto res = solveBiCGStab(Assembler(system).assemble(mesh));
  // Far less than the amount of unknowns
  REQUIRE(res.iterations < 1000);
  auto centers = mesh.cellBarycenters();
  for (CellId cell : mesh.topology.cells()) {
    const size_t row = cell;
    REQUIRE_THAT(res.solution(row),
                 WithinAbs(std::sin(pi * centers(cell, 0)) *
                               std::sinh(pi * centers(cell, 1)) / std::sinh(pi),
                           2e-4));
  }
}

TEST_CASE("The CSR matrix is the same as the dense one", "[solver]") {
  std::mt19937 random(1);
  for (size_t size : {1, 2, 10, 60, 300})
    for (size_t perRow : {1, 5, 40}) {
      // Anywhere, so with duplicates and empty rows. The values are integers,
      // whose sums are exact.
      std::vector<Coeff> coeffs;
      for (size_t i = 0; i < size * perRow; i++)
        coeffs.push_back({uint32_t(random() % size), uint32_t(random() % size),
                          double(random() % 100) - 50});
      const auto sys = makeSystem(coeffs, std::vector<double>(size, 0));
      const auto expected = toDense(sys, size);
      const CsrMatrix matrix = toCsr(sys);
      const auto offsets = toHost(matrix.offsets);
      const auto cols = toHost(matrix.cols);
      const auto values = toHost(matrix.values);
      REQUIRE(matrix.amountRows() == size);
      REQUIRE(offsets(size) == values.size());
      for (size_t row = 0; row < size; row++) {
        std::vector<double> dense(size, 0);
        for (size_t i = offsets(row); i < offsets(row + 1); i++) {
          if (i > offsets(row))
            REQUIRE(cols(i - 1) < cols(i));
          dense[cols(i)] = values(i);
        }
        for (size_t col = 0; col < size; col++)
          REQUIRE(dense[col] == expected(row, col));
      }
    }
}

TEST_CASE("BiCGStab and the direct solver agree on random systems",
          "[solver]") {
  std::mt19937 random(2);
  std::uniform_real_distribution<double> value(-1, 1);
  for (size_t i = 0; i < 100; i++) {
    const size_t size = 1 + random() % 120;
    std::vector<Coeff> coeffs;
    std::vector<double> knowns;
    for (uint32_t row = 0; row < size; row++) {
      double sum = 0;
      for (size_t k = 0; k < 5; k++) {
        coeffs.push_back({row, uint32_t(random() % size), value(random)});
        sum += std::abs(coeffs.back().value);
      }
      // Large enough for the system to have a solution, of any sign
      coeffs.push_back({row, row, (random() % 2 ? 1 : -1) * (1.2 * sum + 0.1)});
      knowns.push_back(value(random));
    }
    const auto sys = makeSystem(coeffs, knowns);
    const auto res = solveBiCGStab(sys);
    const auto expected = solve(sys);
    INFO("system " << i << " of size " << size);
    for (size_t row = 0; row < size; row++)
      REQUIRE_THAT(res.solution(row), WithinAbs(expected(row), 1e-7));
  }
}
