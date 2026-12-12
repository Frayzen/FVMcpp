#include "utils.hpp"

TEST_CASE("1D three cell Laplacian with constant source", "[fvm][1d]") {
  Mesh mesh = createCartesianGrid({0}, {3}, {3});
  auto zero = zeroBoundary(mesh);

  auto sys = assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
    return laplacian(u, j, zero) + 2;
  });

  checkMatrix(sys, {{-3, 1, 0}, {1, -2, 1}, {0, 1, -3}});
  checkKnowns(sys, {-2.0, -2.0, -2.0});
}
