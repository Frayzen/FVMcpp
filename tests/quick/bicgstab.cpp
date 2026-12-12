#include "solver/bicgstab.hpp"
#include "assembler/assembler.hpp"
#include "equation/pde/operators.hpp"
#include "solver/csr_matrix.hpp"
#include "solver/solver.hpp"
#include "system_utils.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <stdexcept>
#include <vector>

using Catch::Matchers::WithinAbs;

static void requireSameAsDirect(const LinearSystemMatrix &sys,
                                double tolerance = 1e-7) {
  const IterativeResult res = solveBiCGStab(sys);
  REQUIRE(res.residual <= 1e-10);
  const auto expected = solve(sys);
  REQUIRE(res.solution.size() == expected.size());
  for (size_t i = 0; i < expected.size(); i++)
    REQUIRE_THAT(res.solution(i), WithinAbs(expected(i), tolerance));
}

TEST_CASE("Group the coefficients by row", "[solver]") {
  // Unordered, with 3 duplicates and an empty row
  const CsrMatrix matrix = toCsr(makeSystem({{3, 1, 5},
                                             {0, 2, 1},
                                             {3, 0, 4},
                                             {0, 0, 2},
                                             {3, 1, 0.5},
                                             {0, 2, -3},
                                             {1, 1, 7},
                                             {3, 1, 0.25}},
                                            {0, 0, 0, 0}));
  const auto offsets = toHost(matrix.offsets);
  const auto cols = toHost(matrix.cols);
  const auto values = toHost(matrix.values);
  const std::vector<size_t> expectedOffsets = {0, 2, 3, 3, 5};
  const std::vector<uint32_t> expectedCols = {0, 2, 1, 0, 1};
  const std::vector<double> expectedValues = {2, -2, 7, 4, 5.75};
  REQUIRE(offsets.size() == expectedOffsets.size());
  for (size_t i = 0; i < offsets.size(); i++)
    REQUIRE(offsets(i) == expectedOffsets[i]);
  REQUIRE(cols.size() == expectedCols.size());
  for (size_t i = 0; i < cols.size(); i++) {
    REQUIRE(cols(i) == expectedCols[i]);
    REQUIRE(values(i) == expectedValues[i]);
  }
  REQUIRE_THROWS_AS(toCsr(makeSystem({{0, 2, 1}}, {0, 0})),
                    std::invalid_argument);
}

TEST_CASE("BiCGStab on small systems", "[solver]") {
  SECTION("not symmetric") {
    requireSameAsDirect(makeSystem({{0, 0, 4},
                                    {0, 1, 1},
                                    {1, 0, -2},
                                    {1, 1, 5},
                                    {1, 2, 1},
                                    {2, 1, 3},
                                    {2, 2, 6}},
                                   {1, -2, 3}));
  }
  SECTION("without diagonal") {
    requireSameAsDirect(makeSystem({{0, 1, 2}, {1, 0, 4}, {1, 1, 1}}, {6, 9}));
  }
  SECTION("with very different scales") {
    requireSameAsDirect(
        makeSystem({{0, 0, 1e6}, {1, 1, 1e-6}, {0, 1, 1}}, {1e6, 2e-6}), 1e-3);
  }
  SECTION("nothing known: the solution is 0") {
    const auto res = solveBiCGStab(makeSystem({{0, 0, 2}, {1, 1, 3}}, {0, 0}));
    REQUIRE(res.iterations == 0);
    REQUIRE(res.solution(0) == 0);
    REQUIRE(res.solution(1) == 0);
  }
}

TEST_CASE("BiCGStab reports its failures", "[solver]") {
  // x + y = 1 and x + y = 2
  REQUIRE_THROWS_AS(solveBiCGStab(makeSystem(
                        {{0, 0, 1}, {0, 1, 1}, {1, 0, 1}, {1, 1, 1}}, {1, 2})),
                    std::runtime_error);
  // An unknown that is in no equation
  REQUIRE_THROWS_AS(solveBiCGStab(makeSystem({{0, 0, 1}}, {1, 1})),
                    std::runtime_error);
  REQUIRE_THROWS_AS(solveBiCGStab(makeSystem({{0, 0, 1}}, {NAN})),
                    std::runtime_error);
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {20, 20});
  BoundFaceField one =
      makeField(mesh, [](const BoundFaceRef &) { return scalar(1); });
  MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
    return div(j, [&](const FaceRef &f) { return grad(u, j, f, one); });
  });
  const auto matrix = Assembler(system).assemble(mesh);
  REQUIRE_THROWS_AS(solveBiCGStab(matrix, {.maxIterations = 3}),
                    std::runtime_error);
}

TEST_CASE("BiCGStab on assembled systems", "[solver]") {
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {12, 9});
  BoundFaceField boundary =
      makeField(mesh, [](const BoundFaceRef &b) { return position(b, 0); });

  // A transport term makes it not symmetric
  MeshArithmetic transport(2, 1, [&](const CellUnknown &u, const CellRef &j) {
    return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); }) +
           sumFaces(j,
                    [&](const FaceRef &f) {
                      return acrossFace(j, f, [&](const CellRef &k) {
                        return 3 * u(k) * normal(j, f, 0);
                      });
                    }) -
           2 * u(j) + 1;
  });
  requireSameAsDirect(Assembler(transport).assemble(mesh));

  MeshArithmetic coupled(2, 2, [&](const CellUnknown &u, const CellRef &j) {
    return matrix({{5, 1}, {-2, 6}}) * u(j) -
           sumCells(j, [&](const CellRef &k) { return u(k); }) -
           matrix({{position(j, 0)}, {1}});
  });
  requireSameAsDirect(Assembler(coupled).assemble(mesh));
}

TEST_CASE("The scale of the known terms does not matter", "[solver]") {
  const auto reference = solveBiCGStab(
      makeSystem({{0, 0, 4}, {0, 1, 1}, {1, 0, -2}, {1, 1, 5}}, {1, -2}));
  for (double scale : {1e-100, 1e-9, 1e12, 1e100}) {
    const auto res = solveBiCGStab(makeSystem(
        {{0, 0, 4}, {0, 1, 1}, {1, 0, -2}, {1, 1, 5}}, {scale, -2 * scale}));
    for (size_t i = 0; i < 2; i++)
      REQUIRE_THAT(res.solution(i) / scale,
                   WithinAbs(reference.solution(i), 1e-9));
  }
}

TEST_CASE("The requested precision is respected", "[solver]") {
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {15, 15});
  MeshArithmetic system(2, 1, [](const CellUnknown &u, const CellRef &j) {
    return 4.1 * u(j) - sumCells(j, [&](const CellRef &k) { return u(k); }) -
           position(j, 0);
  });
  const auto matrix = Assembler(system).assemble(mesh);
  size_t previous = 0;
  for (double tolerance : {1e-2, 1e-5, 1e-8, 1e-12}) {
    const auto res = solveBiCGStab(matrix, {.tolerance = tolerance});
    REQUIRE(res.residual <= tolerance);
    REQUIRE(res.iterations > previous);
    previous = res.iterations;
  }
}
