#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

using Catch::Approx;

#include "mesh/mesh.hpp"

TEST_CASE("Mesh generation - 1D Grid", "[Mesh Generations]") {
  std::vector<double> from = {0.0};
  std::vector<double> to = {2.0};
  std::vector<size_t> amountCells = {4}; // 4 cells, dx = 0.5

  Mesh mesh = createCartesianGrid(from, to, amountCells);
  Geometry &geo = mesh.getGeometry();
  Topology &topo = mesh.getTopology();

  SECTION("Basic sizes and dimensions") {
    REQUIRE(geo.dimension == 1);
    REQUIRE(topo.numCells() == 4);
    REQUIRE(geo.nodes.extent(0) == 5); // 4 cells -> 5 nodes in 1D
  }

  SECTION("Node coordinates") {
    REQUIRE(geo(0, 0) == Approx(0.0));
    REQUIRE(geo(1, 0) == Approx(0.5));
    REQUIRE(geo(2, 0) == Approx(1.0));
    REQUIRE(geo(3, 0) == Approx(1.5));
    REQUIRE(geo(4, 0) == Approx(2.0));
  }

  SECTION("Face barycenters") {
    auto fBary = mesh.faceBarycenters();
    REQUIRE(fBary(0, 0) == Approx(0.0));
    REQUIRE(fBary(1, 0) == Approx(0.5));
    REQUIRE(fBary(2, 0) == Approx(1.0));
    REQUIRE(fBary(3, 0) == Approx(1.5));
    REQUIRE(fBary(4, 0) == Approx(2.0));
  }

  SECTION("Cell barycenters") {
    auto cBary = mesh.cellBarycenters();
    REQUIRE(cBary(0, 0) == Approx(0.25));
    REQUIRE(cBary(1, 0) == Approx(0.75));
    REQUIRE(cBary(2, 0) == Approx(1.25));
    REQUIRE(cBary(3, 0) == Approx(1.75));
  }

  SECTION("Volumes") {
    for (double vol : mesh.cellVolumes()) {
      REQUIRE(vol == Approx(0.5));
    }
    for (double vol : mesh.faceSurfaces()) {
      REQUIRE(vol == Approx(1.0)); // 1D point face has "area" of 1.0
    }
  }

  SECTION("Connectivity maps") {
    // In 1D, each cell i has 2 faces
    for (CellId i = 0; i < topo.numCells(); ++i) {
      auto faces = topo.getCellFaces(i);
      REQUIRE(faces.size == 2);
    }
    // Each face points to exactly 1 node in 1D
    for (FaceId i = 0; i < topo.numFaces(); ++i) {
      auto nodes = topo.getUnorderedFaceNodes(i);
      REQUIRE(nodes.size == 1);
    }
  }
}

TEST_CASE("Mesh generation - 2D Grid", "[Mesh Generations]") {
  std::vector<double> from = {0.0, 0.0};
  std::vector<double> to = {3.0, 2.0};
  std::vector<size_t> amountCells = {3, 2}; // 3x2 cells (dx=1.0, dy=1.0)

  Mesh mesh = createCartesianGrid(from, to, amountCells);
  Geometry &geo = mesh.getGeometry();
  Topology &topo = mesh.getTopology();

  SECTION("Basic sizes and dimensions") {
    REQUIRE(geo.dimension == 2);
    REQUIRE(topo.numCells() == 6);
    REQUIRE(geo.nodes.extent(0) == 12); // (3+1) * (2+1) = 4 * 3 = 12 nodes
  }

  SECTION("Cell barycenters") {
    auto cBary = mesh.cellBarycenters();
    REQUIRE(cBary(0, 0) == Approx(0.5));
    REQUIRE(cBary(0, 1) == Approx(0.5));
  }

  SECTION("Volumes") {
    for (double vol : mesh.cellVolumes()) {
      REQUIRE(vol == Approx(1.0)); // dx * dy = 1 * 1
    }
    for (double vol : mesh.faceSurfaces()) {
      REQUIRE(vol == Approx(1.0)); // face lengths are all 1.0 here
    }
  }

  SECTION("Topology maps") {
    // Every 2D quad cell must have 4 bounding faces
    for (CellId i = 0; i < topo.numCells(); ++i) {
      auto faces = topo.getCellFaces(i);
      REQUIRE(faces.size == 4);
    }

    // Every 2D face is a line segment bound by 2 nodes
    for (FaceId i = 0; i < topo.numFaces(); ++i) {
      auto nodes = topo.getUnorderedFaceNodes(i);
      REQUIRE(nodes.size == 2);
    }
  }
}

TEST_CASE("Mesh generation - 3D Grid", "[Mesh Generations]") {
  std::vector<double> from = {0.0, 0.0, 0.0};
  std::vector<double> to = {1.0, 2.0, 3.0};
  std::vector<size_t> amountCells = {2, 2, 2}; // 2x2x2 = 8 cells

  Mesh mesh = createCartesianGrid(from, to, amountCells);
  Geometry &geo = mesh.getGeometry();
  Topology &topo = mesh.getTopology();

  SECTION("Basic sizes and dimensions") {
    REQUIRE(geo.dimension == 3);
    REQUIRE(topo.numCells() == 8);
    REQUIRE(geo.nodes.extent(0) == 27); // 3 * 3 * 3 = 27 nodes
  }

  // SECTION("Volumes") {
  //   double expected_cell_vol = 0.5 * 1.0 * 1.5; // (1/2) * (2/2) * (3/2)
  //   for (double vol : mesh.cellVolumes()) {
  //     REQUIRE(vol == Approx(expected_cell_vol));
  //   }
  // }

  SECTION("Connectivity maps") {
    // Every 3D hexahedral cell must have 6 bounding faces
    for (CellId i = 0; i < topo.numCells(); ++i) {
      auto faces = topo.getCellFaces(i);
      REQUIRE(faces.size == 6);
    }

    // Every 3D face is a quad bound by 4 nodes
    for (FaceId i = 0; i < topo.numFaces(); ++i) {
      auto nodes = topo.getUnorderedFaceNodes(i);
      REQUIRE(nodes.size == 4);
    }
  }
}
