#include "utils.hpp"

TEST_CASE("Mesh normals", "[mesh][normal]") {
  SECTION("1D: outward, of length 1") {
    Mesh mesh = createCartesianGrid({0}, {1}, {2});
    for (CellId c : mesh.topology.cells()) {
      auto faces = mesh.topology.getCellFaces(c);
      auto nodes = mesh.topology.getCellNodes(c);
      checkCoord(mesh.faceNormal(c, faces[0]), {-1});
      checkCoord(mesh.faceNormal(c, faces[1]), {1});
      checkCoord(mesh.nodeNormal(c, nodes[0]), {-1});
      checkCoord(mesh.nodeNormal(c, nodes[1]), {1});
    }
  }
  SECTION("2D: outward, scaled by the surface") {
    // Cells of size 2 x 1, the face they share is seen from both sides
    Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {2, 1});
    for (CellId c : mesh.topology.cells()) {
      auto faces = mesh.topology.getCellFaces(c); // bottom, right, top, left
      checkCoord(mesh.faceNormal(c, faces[0]), {0, -2});
      checkCoord(mesh.faceNormal(c, faces[1]), {1, 0});
      checkCoord(mesh.faceNormal(c, faces[2]), {0, 2});
      checkCoord(mesh.faceNormal(c, faces[3]), {-1, 0});
      Coord center = mesh.cellBarycenters()[c];
      for (NodeId n : mesh.topology.getCellNodes(c)) {
        Coord out = Coord(mesh.geometry[n]) - center;
        checkCoord(mesh.nodeNormal(c, n),
                   {out.x() > 0 ? 0.5 : -0.5, out.y() > 0 ? 1. : -1.});
      }
    }
  }
}

TEST_CASE("Distance and cell across a face", "[mesh]") {
  // Cells of size 2 x 1
  Mesh mesh = createCartesianGrid({0, 0}, {4, 1}, {2, 1});
  const CellId left = 0, right = 1;
  auto faces = mesh.topology.getCellFaces(left); // bottom, right, top, left

  auto across = mesh.topology.getOppositeCell(left, faces[1]);
  REQUIRE(across.size == 1);
  CHECK(across[0] == right);
  across = mesh.topology.getOppositeCell(right, faces[1]);
  REQUIRE(across.size == 1);
  CHECK(across[0] == left);
  CHECK(mesh.topology.getOppositeCell(left, faces[0]).size == 0);

  CHECK(mesh.distanceAcross(left, faces[0]) == Catch::Approx(0.5));
  CHECK(mesh.distanceAcross(left, faces[1]) == Catch::Approx(2));
  CHECK(mesh.distanceAcross(right, faces[1]) == Catch::Approx(2));
  CHECK(mesh.distanceAcross(left, faces[3]) == Catch::Approx(1));
}
