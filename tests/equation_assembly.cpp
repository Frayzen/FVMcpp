#include "solver/solver.hpp"
#include "utils.hpp"
#include <cmath>

// 2 cells of size 1 in 1D, each one is the only neighbour of the other
TEST_CASE("Equations are assembled in 1D", "[equation][assembly]") {
  Mesh mesh = createCartesianGrid({0}, {2}, {2});

  SECTION("matrix * unknown is not transposed") {
    auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
      return matrix({{1, 2}, {0, 1}}) * u(j);
    });
    checkMatrix(res, {{1, 2, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 2}, {0, 0, 0, 1}});
  }
  SECTION("matrix * sum") {
    auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
      return matrix({{1, 2}, {3, 1}}) *
             sumCells(j, [&](const CellRef &k) { return u(k); });
    });
    checkMatrix(res, {{0, 0, 1, 2}, {0, 0, 3, 1}, {1, 2, 0, 0}, {3, 1, 0, 0}});
  }
  SECTION("the same unknown several times") {
    auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
      return u(j) + u(j) + 3;
    });
    checkMatrix(res, {{2, 0, 0, 0}, {0, 2, 0, 0}, {0, 0, 2, 0}, {0, 0, 0, 2}});
    checkKnowns(res, {-3, -3, -3, -3});
  }
  SECTION("a sum used twice") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      auto s = sumCells(j, [&](const CellRef &k) { return u(k); });
      return u(j) + s - 3 * s;
    });
    checkMatrix(res, {{1, -2}, {-2, 1}});
  }
  SECTION("volume of the root and of nested sums") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return u(j) * volume(j) + sumCells(j, [&](const CellRef &k) {
               return sumCells(
                   k, [&](const CellRef &l) { return u(l) * volume(k) * 2; });
             });
    });
    checkMatrix(res, {{3, 0}, {0, 3}});
  }
  SECTION("sum of an addition") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return sumCells(j, [&](const CellRef &k) { return 2 * u(j) - u(k); });
    });
    checkMatrix(res, {{2, -1}, {-1, 2}});
  }
  SECTION("factors of a sum") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      auto faces = sumFaces(j, [](const FaceRef &f) { return volume(f); });
      return position(j, 0) * faces *
             sumCells(j, [&](const CellRef &k) { return u(k) + u(j); });
    });
    // position * 2 faces
    checkMatrix(res, {{1, 1}, {3, 3}});
  }
  SECTION("division, sin and cos") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return u(j) / (position(j, 0) + 1) + sin(position(j, 0)) +
             2 / cos(position(j, 0));
    });
    checkMatrix(res, {{1 / 1.5, 0}, {0, 1 / 2.5}});
    checkKnowns(res, {-std::sin(0.5) - 2 / std::cos(0.5),
                      -std::sin(1.5) - 2 / std::cos(1.5)});
  }
  SECTION("sin of a vector") {
    auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
      return u(j) + sin(matrix({{1}, {position(j, 0)}}));
    });
    checkKnowns(res,
                {-std::sin(1), -std::sin(0.5), -std::sin(1), -std::sin(1.5)});
  }
  SECTION("the cell across a face is 0 on the boundary") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return u(j) + sumFaces(j, [&](const FaceRef &f) {
               return 5 * acrossFace(j, f, [&](const CellRef &k) {
                        return u(k) + volume(k);
                      });
             });
    });
    checkMatrix(res, {{1, 5}, {5, 1}});
    checkKnowns(res, {-5, -5});
  }
  SECTION("more than 256 indices") {
    for (int i = 0; i < 300; i++)
      assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
        return sumCells(j, [&](const CellRef &k) { return u(k); });
      });
  }
}

TEST_CASE("A cell without neighbours", "[equation][assembly]") {
  Mesh mesh = createCartesianGrid({0}, {1}, {1});
  auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
    return u(j) + sumCells(j, [&](const CellRef &k) { return u(k); });
  });
  checkMatrix(res, {{1}});
}

// Each cell used to overwrite the coefficients of the previous one
TEST_CASE("2D system with several unknowns", "[equation][assembly]") {
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {2, 2});
  auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
    return u(j) + 3 -
           sumCells(j, [&](const CellRef &k) { return u(k) * volume(k); });
  });
  const double v = -0.25;
  checkMatrix(res, {{1, 0, v, 0, v, 0, 0, 0},
                    {0, 1, 0, v, 0, v, 0, 0},
                    {v, 0, 1, 0, 0, 0, v, 0},
                    {0, v, 0, 1, 0, 0, 0, v},
                    {v, 0, 0, 0, 1, 0, v, 0},
                    {0, v, 0, 0, 0, 1, 0, v},
                    {0, 0, v, 0, v, 0, 1, 0},
                    {0, 0, 0, v, 0, v, 0, 1}});
  checkKnowns(res, std::vector<double>(8, -3));
  auto solution = solve(res);
  for (size_t i = 0; i < solution.size(); i++)
    CHECK(solution(i) == Catch::Approx(-6));
}

TEST_CASE("Known terms are accumulated", "[equation][assembly]") {
  // 2 cells in 1D, each one has 2 faces of surface 1
  Mesh mesh = createCartesianGrid({0}, {2}, {2});
  SECTION("over the items of a sum, and with a constant") {
    checkKnowns(assemble(mesh, 1,
                         [](const CellUnknown &u, const CellRef &j) {
                           return u(j) + 3 + sumFaces(j, [&](const FaceRef &f) {
                                    return volume(f);
                                  });
                         }),
                {-5, -5});
  }
  SECTION("separately for each row") {
    checkKnowns(assemble(mesh, 2,
                         [](const CellUnknown &u, const CellRef &j) {
                           return u(j) + matrix({{1}, {10}}) *
                                             sumFaces(j, [&](const FaceRef &f) {
                                               return volume(f);
                                             });
                         }),
                {-2, -20, -2, -20});
  }
}

TEST_CASE("Normals are assembled", "[equation][normal]") {
  // 2 cells of size 2 x 1
  Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {2, 1});
  SECTION("on faces") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return sumFaces(j, [&](const FaceRef &f) {
        return u(j) *
               (normal(j, f, 0) * normal(j, f, 0) +
                10 * normal(j, f, 1) * normal(j, f, 1) + normal(j, f, 0));
      });
    });
    checkMatrix(res, {{82, 0}, {0, 82}});
  }
  SECTION("on nodes, with the volume computed while iterating") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return sumNodes(j, [&](const NodeRef &r) {
        return u(j) * volume(j) *
               (normal(j, r, 0) * normal(j, r, 0) +
                10 * normal(j, r, 1) * normal(j, r, 1) + normal(j, r, 1));
      });
    });
    checkMatrix(res, {{82, 0}, {0, 82}});
  }
  SECTION("of a neighbour, as a matrix coefficient") {
    auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
      return sumCells(j, [&](const CellRef &k) {
        return sumFaces(k, [&](const FaceRef &f) {
          return matrix({{normal(k, f, 1)}}) * normal(k, f, 1) * u(k);
        });
      });
    });
    checkMatrix(res, {{0, 8}, {8, 0}});
  }
  SECTION("the normals of a closed cell cancel out") {
    auto res = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
      return u(j) + sumFaces(j, [&](const FaceRef &f) { return normal(j, f); });
    });
    checkKnowns(res, {0, 0, 0, 0});
  }
}

TEST_CASE("Divergence of a known flux", "[equation][operators]") {
  // Cells of size 2 x 0.5, the divergence of (3x, 5y) is 8 everywhere
  Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {2, 2});
  auto res = assemble(mesh, 1, [](const CellUnknown &u, const CellRef &j) {
    return u(j) + div(j, [](const FaceRef &f) {
             return matrix({{position(f, 0), position(f, 1)}}) *
                    matrix({{3, 0}, {0, 5}});
           });
  });
  checkKnowns(res, {-8, -8, -8, -8});
}
