#include "euler_utils.hpp"
#include "utils.hpp"
#include <random>

/*
 * The kernels share the work between the threads: the mistakes may only appear
 * when there are many more items than threads.
 */

TEST_CASE("The connectivity of a large grid", "[mesh][topology]") {
  const size_t width = 300, height = 200;
  Mesh mesh = createCartesianGrid({0, 0}, {3, 2}, {width, height});
  Topology &topology = mesh.topology;
  REQUIRE(topology.numCells() == width * height);
  REQUIRE(topology.numFaces() == (width + 1) * height + width * (height + 1));
  REQUIRE(topology.numBoundaryFaces() == 2 * (width + height));
  for (size_t x = 0; x < width; x++)
    for (size_t y = 0; y < height; y++) {
      const size_t cell = x * height + y;
      std::vector<size_t> expected;
      if (x > 0)
        expected.push_back(cell - height);
      if (y > 0)
        expected.push_back(cell - 1);
      if (y + 1 < height)
        expected.push_back(cell + 1);
      if (x + 1 < width)
        expected.push_back(cell + height);
      std::vector<size_t> res;
      for (CellId other : topology.getCellNeighbour(cell))
        res.push_back(other);
      std::sort(res.begin(), res.end());
      REQUIRE(res == expected);
    }
  for (double volume : mesh.cellVolumes())
    REQUIRE_THAT(volume, WithinAbs(1e-4, 1e-12));
}

// Compare a system with the same equation computed with loops on the mesh, for
// random values of everything
static void checkAgainstLoops(Mesh &mesh, unsigned seed) {
  std::mt19937 random(seed);
  std::uniform_real_distribution<double> value(-1, 1);
  Topology &topology = mesh.topology;
  const size_t size = topology.numCells();
  CellField a(size, 1), c(size, 1);
  std::vector<double> x(size);
  for (CellId cell : topology.cells()) {
    a(cell, 0) = value(random);
    c(cell, 0) = value(random);
    x[cell] = value(random);
  }
  const auto sys =
      assemble(mesh, 1, [&](const CellUnknown &u, const CellRef &j) {
        return a(j) * u(j) +
               sumFaces(j,
                        [&](const FaceRef &f) {
                          return acrossFace(j, f, [&](const CellRef &k) {
                            return c(k) * (u(k) - u(j)) * normal(j, f, 0) /
                                   distanceAcross(j, f);
                          });
                        }) +
               sumNodes(j,
                        [&](const NodeRef &r) {
                          return normal(j, r, 1) * position(r, 0) *
                                 position(r, 1);
                        }) +
               volume(j) * a(j);
      });

  // A x - b
  std::vector<double> res(size);
  for (size_t i = 0; i < sys.coeffs.size(); i++)
    res[sys.rows(i)] += sys.coeffs(i) * x[sys.cols(i)];
  for (size_t i = 0; i < size; i++)
    res[i] -= sys.knowns(i);

  for (CellId j : topology.cells()) {
    double expected = a(j, 0) * x[j] + mesh.cellVolumes()[j] * a(j, 0);
    for (FaceId f : topology.getCellFaces(j)) {
      const auto opposite = topology.getOppositeCell(j, f);
      if (opposite.size == 1)
        expected += c(opposite[0], 0) * (x[opposite[0]] - x[j]) *
                    mesh.faceNormal(j, f)[0] / mesh.distanceAcross(j, f);
    }
    for (NodeId r : topology.getCellNodes(j))
      expected +=
          mesh.nodeNormal(j, r)[1] * mesh.geometry(r, 0) * mesh.geometry(r, 1);
    INFO("cell " << j);
    REQUIRE_THAT(res[j], WithinAbs(expected, 1e-11));
  }
}

TEST_CASE("Large systems are the same as with loops", "[equation][assembly]") {
  Mesh grid = createCartesianGrid({-1, 0}, {2, 1}, {90, 70});
  checkAgainstLoops(grid, 1);
  // The cells have different shapes
  Mesh airfoil = createAirfoilTunnel(readContour(AIRFOIL), {});
  checkAgainstLoops(airfoil, 2);
}
