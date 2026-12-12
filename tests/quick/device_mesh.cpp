#include "import/contour_reader.hpp"
#include "mesh/airfoil_tunnel.hpp"
#include "mesh/mesh.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

using Catch::Matchers::WithinAbs;

// What the kernels compute from the mesh, for the first face and node of a
// cell. It cannot be in the test itself: nvcc refuses its kernels there.
static HostView<double **> computeOnDevice(const DeviceMesh &mesh,
                                           size_t amountCells, size_t side) {
  DeviceView<double **> res("res", amountCells, 5);
  Kokkos::parallel_for(
      "test", amountCells, KOKKOS_LAMBDA(const size_t cell) {
        const size_t position = mesh.cellFaces.begin(cell) + side;
        const size_t face = mesh.cellFaces.id(position);
        const size_t node = mesh.cellNodes.id(position);
        for (size_t d = 0; d < 2; d++) {
          res(cell, d) = mesh.faceNormal(cell, face, d);
          res(cell, 2 + d) = mesh.nodeNormal(cell, node, d);
        }
        res(cell, 4) = mesh.distanceAcross(cell, face);
      });
  return toHost(res);
}

static void requireSameAsHost(Mesh &mesh) {
  const DeviceMesh device =
      mesh.onDevice(MeshCellNodes | MeshCellBarycenters | MeshFaceBarycenters |
                    MeshFaceNormals);
  for (size_t side = 0; side < 4; side++) {
    const auto res = computeOnDevice(device, mesh.topology.numCells(), side);
    for (CellId cell : mesh.topology.cells()) {
      const FaceId face = mesh.topology.getCellFaces(cell)[side];
      const NodeId node = mesh.topology.getCellNodes(cell)[side];
      const size_t row = cell;
      for (size_t d = 0; d < 2; d++) {
        REQUIRE_THAT(res(row, d),
                     WithinAbs(mesh.faceNormal(cell, face)[d], 1e-14));
        REQUIRE_THAT(res(row, 2 + d),
                     WithinAbs(mesh.nodeNormal(cell, node)[d], 1e-14));
      }
      REQUIRE_THAT(res(row, 4),
                   WithinAbs(mesh.distanceAcross(cell, face), 1e-14));
    }
  }
}

TEST_CASE("The kernels see the same mesh as the host", "[device]") {
  Mesh grid = createCartesianGrid({0, 0}, {2, 1}, {5, 3});
  requireSameAsHost(grid);
  Mesh airfoil = createAirfoilTunnel(
      readContour(MESHES_DIR "/NACA0012_airfoil_contour.vtu"), {.stride = 8});
  requireSameAsHost(airfoil);
}

TEST_CASE("The parts of the mesh can be requested one at a time", "[device]") {
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {3, 3});
  REQUIRE(mesh.onDevice(0).cellVolumes.extent(0) == 0);
  REQUIRE(mesh.onDevice(0).cellFaces.data.extent(0) == 9 * 4);
  REQUIRE(mesh.onDevice(MeshCellVolumes).cellVolumes.extent(0) == 9);
  // The normals need the centers of the cells, which need their nodes
  const DeviceMesh all = mesh.onDevice(MeshFaceNormals | MeshBoundaryFaces);
  REQUIRE(all.faceNormals.extent(0) == mesh.topology.numFaces());
  REQUIRE(all.boundaryToFace.extent(0) == 12);
  // What was requested before is still there
  REQUIRE(all.cellVolumes.extent(0) == 9);
}
