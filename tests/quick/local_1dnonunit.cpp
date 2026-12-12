#include "utils.hpp"

// Every check is done on the interior cell of the mesh, the one that has a
// neighbour on both sides
TEST_CASE("Non-unit mesh values", "[non-unit-mesh][values]") {
  SECTION("Laplacian scales with dx") {
    // Domain length = 6, 3 cells => dx = 2
    Mesh mesh = createCartesianGrid({0}, {6}, {3});
    auto zero = zeroBoundary(mesh);
    auto sys = assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
      return laplacian(u, j, zero);
    });
    auto dense = toDense(sys, 3);

    // dx = 2 -> 1/dx² = 1/4
    REQUIRE(dense(1, 1) == Catch::Approx(-0.5));
    REQUIRE(dense(1, 0) == Catch::Approx(0.25));
    REQUIRE(dense(1, 2) == Catch::Approx(0.25));
    REQUIRE(sys.knowns(1) == Catch::Approx(0.0));
  }

  SECTION("Identity operator unaffected by mesh spacing") {
    Mesh mesh = createCartesianGrid({0}, {10}, {5});
    auto sys = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return u(j) + 3.0;
    });

    // Only the diagonal is stored
    REQUIRE(sys.coeffs.size() == 5);
    REQUIRE(toDense(sys, 5)(1, 1) == Catch::Approx(1.0));
    REQUIRE(sys.knowns(1) == Catch::Approx(-3.0));
  }

  SECTION("Reaction-diffusion on non-unit mesh") {
    // dx = 2
    Mesh mesh = createCartesianGrid({0}, {6}, {3});
    auto zero = zeroBoundary(mesh);
    auto sys = assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
      return u(j) + laplacian(u, j, zero) - 5.0;
    });
    auto dense = toDense(sys, 3);

    // u + Laplacian(u)
    // self = 1 - 2/dx² = 1 - 2/4 = 0.5
    // neighbors = 1/dx² = 0.25
    REQUIRE(dense(1, 1) == Catch::Approx(0.5));
    REQUIRE(dense(1, 0) == Catch::Approx(0.25));
    REQUIRE(dense(1, 2) == Catch::Approx(0.25));
    REQUIRE(sys.knowns(1) == Catch::Approx(5.0));
  }
}
