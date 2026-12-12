#include "utils.hpp"
#include <numeric>
#include <stdexcept>

static double sum(const std::ranges::range auto &values) {
  double res = 0;
  for (double value : values)
    res += value;
  return res;
}

TEST_CASE("The grid can be anywhere", "[mesh]") {
  Mesh mesh = createCartesianGrid({-3, 10}, {-1, 10.5}, {4, 5});
  CHECK(sum(mesh.cellVolumes()) == Catch::Approx(2 * 0.5));
  // 5 vertical lines of length 0.5, 6 horizontal ones of length 2
  CHECK(sum(mesh.faceSurfaces()) == Catch::Approx(5 * 0.5 + 6 * 2));
  checkCoord(Coord(mesh.cellBarycenters()[0]), {-2.75, 10.05});
  checkCoord(Coord(mesh.cellBarycenters()[19]), {-1.25, 10.45});
}

TEST_CASE("The normals of a cell cancel each other", "[mesh][normal]") {
  Mesh mesh = createCartesianGrid({0, 0}, {3, 1}, {4, 5});
  for (CellId cell : mesh.topology.cells()) {
    Coord faces(2), nodes(2);
    for (FaceId face : mesh.topology.getCellFaces(cell)) {
      faces += mesh.faceNormal(cell, face);
      CHECK(mesh.faceNormal(cell, face).length() ==
            Catch::Approx(mesh.faceSurfaces()[face]));
    }
    for (NodeId node : mesh.topology.getCellNodes(cell))
      nodes += mesh.nodeNormal(cell, node);
    checkCoord(faces, {0, 0});
    checkCoord(nodes, {0, 0});
  }
}

TEST_CASE("The normals point to the other cell", "[mesh][normal]") {
  Mesh mesh = createCartesianGrid({0, 0}, {3, 1}, {4, 5});
  for (FaceId face : mesh.topology.faces()) {
    const auto cells = mesh.topology.getFaceCells(face);
    const Coord normal = mesh.faceNormal(cells[0], face);
    const Coord from = mesh.cellBarycenters()[cells[0]];
    const Coord to = cells.size == 2 ? Coord(mesh.cellBarycenters()[cells[1]])
                                     : Coord(mesh.faceBarycenters()[face]);
    CHECK(dot(normal, to - from) > 0);
    CHECK(mesh.distanceAcross(cells[0], face) ==
          Catch::Approx(from.distance(to)));
    if (cells.size == 2)
      checkCoord(mesh.faceNormal(cells[1], face) + normal, {0, 0});
  }
}

// A wrong value would be worse than an error
TEST_CASE("What is not implemented in 3D is rejected", "[mesh]") {
  Mesh mesh = createCartesianGrid({0, 0, 0}, {1, 1, 1}, {2, 2, 2});
  CHECK_THROWS_AS(mesh.topology.getCellNodes(0), std::runtime_error);
  CHECK_THROWS_AS(mesh.cellVolumes(), std::runtime_error);
  CHECK_THROWS_AS(mesh.faceSurfaces(), std::runtime_error);
  CHECK_THROWS_AS(mesh.cellBarycenters(), std::runtime_error);
  CHECK_THROWS_AS(mesh.faceNormal(0, 0), std::runtime_error);
  CHECK_THROWS_AS(assemble(mesh, 1,
                           [](const CellUnknown &u, const CellRef &j) {
                             return u(j) * volume(j);
                           }),
                  std::runtime_error);
  // This one is
  checkCoord(Coord(mesh.faceBarycenters()[0]), {0.25, 0.25, 0});
}
