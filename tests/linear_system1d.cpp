#include "assembler/assembler.hpp"
#include "pde/symbols.hpp"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

using namespace Catch;

#include <catch2/catch_test_macros.hpp>

#include <vector>

TEST_CASE("1D three cell Laplacian with constant source", "[fvm][1d]") {
  constexpr size_t nbCells = 3;

  Mesh mesh = createCartesianGrid({0}, {3}, {nbCells});

  Symbols s(mesh, 1);

  auto u = s.createUnknown();

  auto pde = div(grad(u)) + 2;

  auto [global_data, rpn_pipeline] = pde.create();

  FVMAssembler assembler(rpn_pipeline, mesh);

  LinearSystemMatrix sys = assembler.assemble(global_data);

  const std::vector<std::vector<double>> expected = {
      {-3, 1, 0}, {1, -2, 1}, {0, 1, -3}};

  auto dense = toDense(sys, nbCells);

  for (size_t r = 0; r < nbCells; ++r) {
    for (size_t c = 0; c < nbCells; ++c) {
      INFO("Matrix mismatch at (" << r << "," << c << ")");

      CHECK(dense[r][c] == Catch::Approx(expected[r][c]).margin(1e-12));
    }
  }

  const std::vector<double> expectedRhs = {-2.0, -2.0, -2.0};

  auto rhs = sys.getKnowns();

  REQUIRE(rhs.size() == expectedRhs.size());

  for (size_t i = 0; i < rhs.size(); ++i) {
    INFO("RHS mismatch at " << i);

    CHECK(rhs[i] == Catch::Approx(expectedRhs[i]).margin(1e-12));
  }
}
