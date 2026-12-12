#include "solver/bicgstab.hpp"
#include "utils.hpp"
#include <cmath>
#include <functional>
#include <sstream>

/*
 * What must be true for any equation: the same one written in two ways gives
 * the same system.
 */

using Equation = std::function<ASTPtr(const CellUnknown &, const CellRef &)>;

static void checkSameSystem(Mesh &mesh, size_t unknownSize, const Equation &a,
                            const Equation &b) {
  const auto sysA = assemble(mesh, unknownSize, a);
  const auto sysB = assemble(mesh, unknownSize, b);
  const size_t size = mesh.topology.numCells() * unknownSize;
  REQUIRE(sysA.knowns.size() == size);
  REQUIRE(sysB.knowns.size() == size);
  const auto denseA = toDense(sysA, size), denseB = toDense(sysB, size);
  for (size_t row = 0; row < size; row++) {
    INFO("row " << row);
    CHECK(sysA.knowns(row) == Catch::Approx(sysB.knowns(row)).margin(1e-12));
    for (size_t col = 0; col < size; col++)
      REQUIRE(denseA(row, col) ==
              Catch::Approx(denseB(row, col)).margin(1e-12));
  }
}

static ASTPtr sumNeighbours(const CellUnknown &u, const CellRef &j) {
  return sumCells(j, [&](const CellRef &k) { return u(k); });
}

TEST_CASE("The way an equation is written does not matter", "[equation]") {
  Mesh mesh = createCartesianGrid({0, 0}, {3, 1}, {3, 4});
  SECTION("order of the terms") {
    checkSameSystem(
        mesh, 1,
        [](const CellUnknown &u, const CellRef &j) {
          return 2 * u(j) + sumNeighbours(u, j) - 5;
        },
        [](const CellUnknown &u, const CellRef &j) {
          return -5 + sumNeighbours(u, j) + u(j) * 2;
        });
  }
  SECTION("factorisation") {
    checkSameSystem(
        mesh, 1,
        [](const CellUnknown &u, const CellRef &j) {
          return volume(j) * (u(j) + sumNeighbours(u, j) - position(j, 0));
        },
        [](const CellUnknown &u, const CellRef &j) {
          return volume(j) * u(j) + volume(j) * sumNeighbours(u, j) -
                 volume(j) * position(j, 0);
        });
  }
  SECTION("a factor inside of a sum or out of it") {
    checkSameSystem(
        mesh, 1,
        [](const CellUnknown &u, const CellRef &j) {
          return u(j) + sumCells(j, [&](const CellRef &k) {
                   return position(j, 1) * (u(k) - volume(k));
                 });
        },
        [](const CellUnknown &u, const CellRef &j) {
          return u(j) + position(j, 1) * sumCells(j, [&](const CellRef &k) {
                          return u(k) - volume(k);
                        });
        });
  }
  SECTION("a matrix or the sum of two") {
    checkSameSystem(
        mesh, 2,
        [](const CellUnknown &u, const CellRef &j) {
          return matrix({{2, 1}, {3, 5}}) * u(j) - matrix({{1}, {7}});
        },
        [](const CellUnknown &u, const CellRef &j) {
          return matrix({{2, 0}, {0, 5}}) * u(j) - matrix({{1}, {0}}) +
                 matrix({{0, 1}, {3, 0}}) * u(j) - matrix({{0}, {7}});
        });
  }
  SECTION("the neighbours through the faces") {
    checkSameSystem(
        mesh, 1,
        [](const CellUnknown &u, const CellRef &j) {
          return u(j) + sumNeighbours(u, j);
        },
        [](const CellUnknown &u, const CellRef &j) {
          return u(j) + sumFaces(j, [&](const FaceRef &f) {
                   return acrossFace(j, f,
                                     [&](const CellRef &k) { return u(k); });
                 });
        });
  }
  SECTION("several divisions") {
    checkSameSystem(
        mesh, 1,
        [](const CellUnknown &u, const CellRef &j) {
          return u(j) / volume(j) / 4 - 1 / volume(j);
        },
        [](const CellUnknown &u, const CellRef &j) {
          return (u(j) - 4) / (4 * volume(j));
        });
  }
}

TEST_CASE("The laplacian has the expected properties", "[equation]") {
  Mesh mesh = createCartesianGrid({0, 0}, {3, 1}, {5, 4});
  const size_t size = mesh.topology.numCells();
  auto zero = zeroBoundary(mesh);
  SECTION("it is symmetric, with a dominant diagonal") {
    const auto sys =
        assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
          return laplacian(u, j, zero) * volume(j);
        });
    const auto dense = toDense(sys, size);
    for (size_t row = 0; row < size; row++) {
      double others = 0;
      for (size_t col = 0; col < size; col++) {
        CHECK(dense(row, col) == Catch::Approx(dense(col, row)).margin(1e-12));
        if (col != row) {
          CHECK(dense(row, col) >= 0);
          others += dense(row, col);
        }
      }
      CHECK(-dense(row, row) >= others - 1e-12);
    }
  }
  SECTION("the one of a constant is 0 when nothing goes through the boundary") {
    const auto dense =
        toDense(assemble(mesh, 1,
                         [&](const CellUnknown &u, const CellRef &j) {
                           return laplacian(u, j, Neumann{zero});
                         }),
                size);
    for (size_t row = 0; row < size; row++) {
      double total = 0;
      for (size_t col = 0; col < size; col++)
        total += dense(row, col);
      CHECK(total == Catch::Approx(0).margin(1e-11));
    }
  }
}

TEST_CASE("Solutions that are known exactly", "[equation][solver]") {
  SECTION("a linear profile in 1D") {
    Mesh mesh = createCartesianGrid({1}, {3}, {10});
    auto boundary = makeField(
        mesh, [](const BoundFaceRef &b) { return 4 * position(b, 0); });
    const auto res = solveBiCGStab(
        assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
          return laplacian(u, j, boundary);
        }));
    for (CellId cell : mesh.topology.cells())
      CHECK(res.solution(size_t(cell)) ==
            Catch::Approx(4 * mesh.cellBarycenters()(cell, 0)));
  }
  SECTION("two linked unknowns on each cell") {
    Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {3, 3});
    // u + v = x + 2 and u - v = x
    const auto res = solveBiCGStab(
        assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
          return matrix({{1, 1}, {1, -1}}) * u(j) -
                 position(j, 0) * matrix({{1}, {1}}) - matrix({{2}, {0}});
        }));
    for (CellId cell : mesh.topology.cells()) {
      CHECK(res.solution(2 * size_t(cell)) ==
            Catch::Approx(mesh.cellBarycenters()(cell, 0) + 1));
      CHECK(res.solution(2 * size_t(cell) + 1) == Catch::Approx(1));
    }
  }
  SECTION("a system in 3D, that only needs the neighbours") {
    Mesh mesh = createCartesianGrid({0, 0, 0}, {1, 1, 1}, {3, 4, 5});
    // With u = 2 everywhere
    const auto res = solveBiCGStab(
        assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
          return 7 * u(j) - sumNeighbours(u, j) - 14 +
                 sumCells(j, [](const CellRef &) { return scalar(2); });
        }));
    for (size_t i = 0; i < res.solution.size(); i++)
      CHECK(res.solution(i) == Catch::Approx(2));
  }
}

TEST_CASE("A linear system is converted and printed", "[matrix]") {
  LinearSystemMatrix sys(3, 2);
  sys.setUnknown(0, 1.5, 0, 1);
  sys.setUnknown(1, 2, 0, 1); // same place
  sys.setUnknown(2, -1, 1, 0);
  sys.addKnown(1, 4);
  sys.addKnown(1, 0.5);
  checkMatrix(sys, {{0, 3.5}, {-1, 0}});
  checkKnowns(sys, {0, 4.5});
  std::ostringstream res;
  res << sys;
  CHECK(res.str().find("3.5") != std::string::npos);
  CHECK(res.str().find("b[1] = 4.5") != std::string::npos);
}
