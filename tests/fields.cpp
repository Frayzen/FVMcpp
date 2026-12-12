#include "solver/solver.hpp"
#include "utils.hpp"

template <typename Field>
static void checkField(const Field &field,
                       const std::vector<std::vector<double>> &expected) {
  REQUIRE(field.size() == expected.size());
  for (size_t i = 0; i < expected.size(); i++) {
    REQUIRE(field.getItemSize() == expected[i].size());
    for (size_t row = 0; row < expected[i].size(); row++) {
      INFO("item " << i << ", row " << row);
      CHECK(field(i, row) == Catch::Approx(expected[i][row]).margin(1e-12));
    }
  }
}

TEST_CASE("Fields are computed on every type of item", "[field]") {
  // 2 cells of size 2
  Mesh mesh = createCartesianGrid({0}, {4}, {2});

  SECTION("cells, with a sum and a constant") {
    auto field = makeField(mesh, [](const CellRef &j) {
      return volume(j) * position(j, 0) + 10 +
             sumFaces(j, [](const FaceRef &f) { return position(f, 0); });
    });
    checkField(field, {{2 + 10 + 2}, {6 + 10 + 6}});
  }
  SECTION("faces") {
    checkField(makeField(mesh, [](const FaceRef &f) { return position(f, 0); }),
               {{0}, {2}, {4}});
  }
  SECTION("nodes") {
    checkField(
        makeField(mesh, [](const NodeRef &r) { return 2 * position(r, 0); }),
        {{0}, {4}, {8}});
  }
  SECTION("boundary faces") {
    checkField(makeField(mesh,
                         [](const BoundFaceRef &b) {
                           return position(b, 0) + volume(b);
                         }),
               {{1}, {5}});
  }
  SECTION("constant") {
    checkField(makeField(mesh, [](const CellRef &) { return scalar(3); }),
               {{3}, {3}});
  }
  SECTION("several rows") {
    checkField(makeField(mesh,
                         [](const CellRef &j) {
                           return matrix({{position(j, 0)}, {7}});
                         }),
               {{1, 7}, {3, 7}});
  }
  SECTION("with a MeshArithmetic") {
    MeshArithmetic expression(1,
                              [](const CellRef &j) { return position(j, 0); });
    checkField(Assembler(expression).compute<ItemId::cell>(mesh), {{1}, {3}});
  }
}

TEST_CASE("Fields are used in other expressions", "[field]") {
  Mesh mesh = createCartesianGrid({0}, {4}, {2});
  auto scalarField =
      makeField(mesh, [](const CellRef &j) { return position(j, 0); });
  auto vectorField = makeField(mesh, [&](const CellRef &j) {
    return matrix({{scalarField(j, 0)}, {7}});
  });

  SECTION("of an equation, each row reading several fields") {
    auto res = assemble(mesh, 2, [&](const CellUnknown &u, const CellRef &j) {
      return scalarField(j) * u(j) + vectorField(j) +
             sumCells(j, [&](const CellRef &k) {
               return scalarField(k) * vectorField(k);
             });
    });
    checkMatrix(res, {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 3, 0}, {0, 0, 0, 3}});
    checkKnowns(res, {-1 - 9, -7 - 21, -3 - 1, -7 - 7});
  }
  SECTION("of another field") {
    checkField(makeField(mesh,
                         [&](const CellRef &j) {
                           return scalarField(j) * vectorField(j, 1) -
                                  vectorField(j, 0);
                         }),
               {{6}, {18}});
  }
}

TEST_CASE("Boundary conditions are given by a field", "[field][boundary]") {
  SECTION("different values on each side") {
    Mesh mesh = createCartesianGrid({0}, {3}, {3});
    auto boundary = makeField(mesh, [](const BoundFaceRef &b) {
      return 2 + position(b, 0); // 2 on the left, 5 on the right
    });
    auto res = assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
      return laplacian(u, j, boundary);
    });
    checkMatrix(res, {{-3, 1, 0}, {1, -2, 1}, {0, 1, -3}});
    // The boundary is at a distance of 1/2 of the cells
    checkKnowns(res, {-2 * 2, 0, -2 * 5});
  }
  SECTION("one value per row of the unknown, or one for all of them") {
    Mesh mesh = createCartesianGrid({0}, {1}, {1});
    auto perRow = makeField(
        mesh, [](const BoundFaceRef &) { return matrix({{1}, {10}}); });
    auto shared =
        makeField(mesh, [](const BoundFaceRef &) { return scalar(3); });
    checkKnowns(assemble(mesh, 2,
                         [&](const CellUnknown &u, const CellRef &j) {
                           return laplacian(u, j, perRow);
                         }),
                {-4, -40});
    checkKnowns(assemble(mesh, 2,
                         [&](const CellUnknown &u, const CellRef &j) {
                           return laplacian(u, j, shared);
                         }),
                {-12, -12});
  }
  SECTION("a linear solution is exactly recovered in 2D") {
    Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {4, 3});
    auto exact = [](const auto &i) -> ASTPtr {
      return 3 * position(i, 0) - 5 * position(i, 1) + 1;
    };
    auto boundary =
        makeField(mesh, [&](const BoundFaceRef &b) { return exact(b); });
    auto expected = makeField(mesh, [&](const CellRef &j) { return exact(j); });

    auto res =
        solve(assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
          return laplacian(u, j, boundary);
        }));
    REQUIRE(res.size() == expected.size());
    for (size_t i = 0; i < res.size(); i++)
      CHECK(res(i) == Catch::Approx(expected(i, 0)).margin(1e-10));
  }
}

TEST_CASE("Neumann boundary conditions", "[field][boundary]") {
  SECTION("the derivative only appears in the known terms") {
    Mesh mesh = createCartesianGrid({0}, {3}, {3});
    Neumann boundary{makeField(mesh, [](const BoundFaceRef &b) {
      return 2 + position(b, 0); // 2 on the left, 5 on the right
    })};
    auto res = assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
      return laplacian(u, j, boundary);
    });
    checkMatrix(res, {{-1, 1, 0}, {1, -2, 1}, {0, 1, -1}});
    checkKnowns(res, {-2, 0, -5});
  }
  SECTION("it is scaled by the surface and the volume") {
    // One cell of size 2 x 0.5: 2 * (0.5 + 2) / 1 for a derivative of 1
    Mesh mesh = createCartesianGrid({0, 0}, {2, 0.5}, {1, 1});
    Neumann perRow{makeField(
        mesh, [](const BoundFaceRef &) { return matrix({{1}, {10}}); })};
    Neumann shared{
        makeField(mesh, [](const BoundFaceRef &) { return scalar(1); })};
    checkKnowns(assemble(mesh, 2,
                         [&](const CellUnknown &u, const CellRef &j) {
                           return u(j) + laplacian(u, j, perRow);
                         }),
                {-5, -50});
    checkKnowns(assemble(mesh, 2,
                         [&](const CellUnknown &u, const CellRef &j) {
                           return u(j) + laplacian(u, j, shared);
                         }),
                {-5, -5});
  }
  SECTION("mixed with Dirichlet, a linear solution is exactly recovered") {
    Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {4, 3});
    auto exact = [](const auto &i) -> ASTPtr {
      return 3 * position(i, 0) - 5 * position(i, 1) + 1;
    };
    auto expected = makeField(mesh, [&](const CellRef &j) { return exact(j); });
    auto value =
        makeField(mesh, [&](const BoundFaceRef &b) { return exact(b); });

    // Dirichlet on the left side (x = 0), Neumann on the 3 others. The values
    // that must not be used are set to something wrong.
    const size_t amount = mesh.topology.numBoundaryFaces();
    BoundFaceField isDirichlet(amount, 1);
    Neumann neumann{BoundFaceField(amount, 1)};
    for (BoundFaceId b = 0; b < amount; b++) {
      FaceId face = mesh.topology.getBoundFaceToFace()[b];
      CellId cell = mesh.topology.getFaceCells(face)[0];
      Coord normal = mesh.faceNormal(cell, face).normalized();
      const bool isLeft = normal.x() < -0.5;
      isDirichlet(b, 0) = isLeft ? 1 : 0;
      neumann.derivative(b, 0) =
          isLeft ? 1000 : 3 * normal.x() - 5 * normal.y();
      if (!isLeft)
        value(b, 0) = 1000;
    }

    auto res =
        solve(assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
          return div(j, [&](const FaceRef &f) {
            auto neumannGrad = grad(u, j, f, neumann);
            auto dirichletGrad = grad(u, j, f, value);
            return neumannGrad +
                   onBoundary(f, isDirichlet) * (dirichletGrad - neumannGrad);
          });
        }));
    REQUIRE(res.size() == expected.size());
    for (size_t i = 0; i < res.size(); i++)
      CHECK(res(i) == Catch::Approx(expected(i, 0)).margin(1e-10));
  }
}
