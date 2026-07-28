#include "assembler/assembler.hpp"
#include "pde/symbols.hpp"
#include <Eigen/Eigen>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <numbers>
#include <vector>

using namespace Catch;

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numbers>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <numbers>
#include <vector>

TEST_CASE("5x5 Poisson FVM assembly golden test", "[fvm][assembly]") {
  constexpr size_t N = 25;

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {5, 5});

  Symbols s(mesh, 1);

  auto u = s.createUnknown();
  auto x = s.createXVar();
  auto y = s.createYVar();

  constexpr double pi = std::numbers::pi;

  auto pde = div(grad(u)) + 8.0 * pi * pi * sin(2 * pi * x) * sin(2 * pi * y);

  auto [global_data, rpn_pipeline] = pde.create();

  FVMAssembler assembler(rpn_pipeline, mesh);

  LinearSystemMatrix sys = assembler.assemble(global_data);

  const std::vector<double> expectedMatrix = {
      -150, 25, 0,    0,  0,  25,   0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  25,
      -125, 25, 0,    0,  0,  25,   0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  25,
      -125, 25, 0,    0,  0,  25,   0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  25,
      -125, 25, 0,    0,  0,  25,   0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  25,
      -150, 0,  0,    0,  0,  25,   0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,

      25,   0,  0,    0,  0,  -125, 25, 0,    0,  0,  25,   0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      25,   0,  0,    0,  25, -100, 25, 0,    0,  0,  25,   0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      25,   0,  0,    0,  25, -100, 25, 0,    0,  0,  25,   0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      25,   0,  0,    0,  25, -100, 25, 0,    0,  0,  25,   0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      25,   0,  0,    0,  25, -125, 0,  0,    0,  0,  25,   0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,

      0,    0,  0,    0,  0,  25,   0,  0,    0,  0,  -125, 25, 0,
      0,    0,  25,   0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  25,   0,  0,    0,  25, -100, 25, 0,
      0,    0,  25,   0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  25,   0,  0,    0,  25, -100, 25, 0,
      0,    0,  25,   0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  25,   0,  0,    0,  25, -100, 25, 0,
      0,    0,  25,   0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  25,   0,  0,    0,  25, -125, 0,  0,
      0,    0,  25,   0,  0,  0,    0,  0,

      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  25,   0,  0,
      0,    0,  -125, 25, 0,  0,    0,  25,   0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  25,   0,  0,
      0,    25, -100, 25, 0,  0,    0,  25,   0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  25,   0,  0,
      0,    25, -100, 25, 0,  0,    0,  25,   0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  25,   0,  0,
      0,    25, -100, 25, 0,  0,    0,  25,   0,  0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  25,   0,  0,
      0,    25, -125, 0,  0,  0,    0,  25,

      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  25,   0,  0,  0,    0,  -150, 25, 0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  25,   0,  0,  0,    25, -125, 25, 0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  25,   0,  0,  0,    25, -125, 25, 0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  25,   0,  0,  0,    25, -125, 25, 0,  0,    0,  0,
      0,    0,  0,    0,  0,  0,    0,  0,    0,  0,  0,    0,  0,
      0,    0,  25,   0,  0,  0,    25, -150};

  auto dense = toDense(sys, N);

  for (size_t r = 0; r < N; ++r) {
    for (size_t c = 0; c < N; ++c) {
      INFO("Matrix mismatch at (" << r << "," << c << ")");

      CHECK(dense[r][c] ==
            Catch::Approx(expectedMatrix[r * N + c]).margin(1e-10));
    }
  }

  const std::vector<double> expectedRhs = {
      -27.2789, -44.1382, 0.0,      44.1382, 27.2789,  -44.1382, -71.4171,
      0.0,      71.4171,  44.1382,  0.0,     0.0,      0.0,      0.0,
      0.0,      44.1382,  71.4171,  0.0,     -71.4171, -44.1382, 27.2789,
      44.1382,  0.0,      -44.1382, -27.2789};

  auto rhs = sys.getKnowns();

  REQUIRE(rhs.size() == expectedRhs.size());

  for (size_t i = 0; i < rhs.size(); ++i) {
    INFO("RHS mismatch at " << i);

    CHECK(rhs[i] == Catch::Approx(expectedRhs[i]).margin(1e-4));
  }
}
