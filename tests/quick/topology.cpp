#include "utils.hpp"
#include <set>
#include <sstream>
#include <stdexcept>

// Properties that are true for any mesh
static void checkTopology(Mesh &mesh) {
  Topology &topology = mesh.topology;
  size_t amountSides = 0, amountBoundary = 0;
  for (CellId cell : topology.cells()) {
    std::multiset<size_t> neighbours, opposites;
    for (CellId other : topology.getCellNeighbour(cell))
      neighbours.insert(other);
    for (FaceId face : topology.getCellFaces(cell)) {
      amountSides++;
      const auto cells = topology.getFaceCells(face);
      const auto opposite = topology.getOppositeCell(cell, face);
      REQUIRE((cells[0] == cell || (cells.size == 2 && cells[1] == cell)));
      REQUIRE(opposite.size == cells.size - 1);
      REQUIRE(topology.isBoundaryFace(face) == (opposite.size == 0));
      if (opposite.size == 0)
        continue;
      opposites.insert(opposite[0]);
      // Going through the face twice leads back to the cell
      REQUIRE(topology.getOppositeCell(opposite[0], face)[0] == cell);
    }
    REQUIRE(neighbours == opposites);
  }
  for (FaceId face : topology.faces()) {
    const auto boundary = topology.getFaceBoundFace(face);
    REQUIRE(boundary.size == (topology.isBoundaryFace(face) ? 1 : 0));
    if (boundary.size == 0)
      continue;
    // They are numbered in the order of the faces
    REQUIRE(boundary[0] == BoundFaceId(amountBoundary));
    REQUIRE(topology.getBoundFaceToFace()[boundary[0]] == face);
    amountBoundary++;
  }
  REQUIRE(topology.numBoundaryFaces() == amountBoundary);
  // Each face has 2 sides, except on the boundary
  REQUIRE(amountSides == 2 * topology.numFaces() - amountBoundary);
}

TEST_CASE("The connectivity of a mesh is consistent", "[mesh][topology]") {
  SECTION("1D") {
    Mesh mesh = createCartesianGrid({0}, {1}, {7});
    checkTopology(mesh);
    REQUIRE(mesh.topology.numBoundaryFaces() == 2);
  }
  SECTION("2D") {
    Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {5, 3});
    checkTopology(mesh);
    REQUIRE(mesh.topology.numFaces() == 6 * 3 + 5 * 4);
    REQUIRE(mesh.topology.numBoundaryFaces() == 16);
  }
  SECTION("3D") {
    Mesh mesh = createCartesianGrid({0, 0, 0}, {1, 1, 1}, {4, 3, 2});
    checkTopology(mesh);
    REQUIRE(mesh.topology.numFaces() == 5 * 3 * 2 + 4 * 4 * 2 + 4 * 3 * 3);
    REQUIRE(mesh.topology.numBoundaryFaces() == 2 * (6 + 8 + 12));
  }
  SECTION("a single cell") {
    Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {1, 1});
    checkTopology(mesh);
    REQUIRE(mesh.topology.getCellNeighbour(0).size == 0);
  }
}

TEST_CASE("The neighbours of a cell of a grid", "[mesh][topology]") {
  // Numbered along y first: the cell (x, y) is 3 x + y
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {4, 3});
  auto neighbours = [&](size_t cell) {
    std::set<size_t> res;
    for (CellId other : mesh.topology.getCellNeighbour(cell))
      res.insert(other);
    return res;
  };
  CHECK(neighbours(0) == std::set<size_t>{1, 3});
  CHECK(neighbours(4) == std::set<size_t>{1, 3, 5, 7});
  CHECK(neighbours(11) == std::set<size_t>{8, 10});
}

TEST_CASE("The nodes of a cell go around it", "[mesh][topology]") {
  Mesh mesh = createCartesianGrid({0, 0}, {3, 2}, {3, 2});
  for (CellId cell : mesh.topology.cells()) {
    const auto nodes = mesh.topology.getCellNodes(cell);
    REQUIRE(nodes.size == 4);
    // Surface with a sign: negative if they were clockwise, and lower than 1 if
    // two sides were crossing each other
    double surface = 0;
    for (size_t i = 0; i < 4; i++) {
      const NodeId a = nodes[i], b = nodes[(i + 1) % 4];
      surface += (mesh.geometry(a, 0) * mesh.geometry(b, 1) -
                  mesh.geometry(b, 0) * mesh.geometry(a, 1)) /
                 2;
    }
    REQUIRE(surface == Catch::Approx(1));
  }
}

TEST_CASE("The nodes of a face are ordered for each cell", "[mesh][topology]") {
  auto orderedNodes = [](Mesh &mesh, CellId cell, FaceId face) {
    const auto nodes = mesh.topology.getFaceNodes(cell, face);
    std::vector<size_t> res;
    for (NodeId node : nodes)
      res.push_back(node);
    REQUIRE(res.size() == nodes.size);
    for (size_t i = 0; i < res.size(); i++)
      REQUIRE(nodes[i] == NodeId(res[i]));
    return res;
  };
  Mesh flat = createCartesianGrid({0, 0}, {1, 1}, {3, 2});
  Mesh volumic = createCartesianGrid({0, 0, 0}, {1, 1, 1}, {2, 2, 2});
  for (Mesh *mesh : {&flat, &volumic})
    for (FaceId face : mesh->topology.faces()) {
      const auto cells = mesh->topology.getFaceCells(face);
      auto nodes = orderedNodes(*mesh, cells[0], face);
      REQUIRE(nodes.size() == (mesh == &flat ? 2 : 4));
      if (cells.size == 1)
        continue;
      // The cell on the other side sees them in the opposite order
      std::reverse(nodes.begin(), nodes.end());
      REQUIRE(orderedNodes(*mesh, cells[1], face) == nodes);
    }
}

TEST_CASE("A topology is printed", "[mesh][topology]") {
  Mesh mesh = createCartesianGrid({0}, {1}, {2});
  std::ostringstream res;
  res << mesh.topology;
  CHECK(res.str().find("Cells     : 2") != std::string::npos);
  CHECK(res.str().find("Cell 1 : [1, 2]") != std::string::npos);
}
