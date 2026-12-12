#include "euler/wind_tunnel.hpp"
#include "import/contour_reader.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

using Catch::Matchers::WithinAbs;

static const std::string AIRFOIL = MESHES_DIR "/NACA0012_airfoil_contour.vtu";

static void requireSame(const Conserved &a, const Conserved &b) {
  for (size_t i = 0; i < a.size(); i++)
    REQUIRE_THAT(a[i], WithinAbs(b[i], 1e-12));
}

TEST_CASE("Conversion of a gas state", "[euler]") {
  const GasState state = {1.2, {0.3, -0.4}, 0.7};
  requireSame(GasState::fromConserved(state.toConserved()).toConserved(),
              state.toConserved());
  // p / (gamma - 1) + density * speed^2 / 2
  REQUIRE_THAT(state.energy(), WithinAbs(0.7 / 0.4 + 1.2 * 0.25 / 2, 1e-12));
}

TEST_CASE("HLLC flux", "[euler]") {
  const Vector2 normal = {0.6, 0.8}, opposite = {-0.6, -0.8};
  const GasState a = {1, {0.3, 0.2}, 1}, b = {0.4, {-0.1, 0.5}, 0.3};

  SECTION("is the exact one between identical states") {
    requireSame(hllcFlux(a, a, normal), eulerFlux(a, normal));
  }
  SECTION("HLL is also exact between identical or supersonic states") {
    requireSame(hllFlux(a, a, normal), eulerFlux(a, normal));
    requireSame(hllFlux({1, {3, 4}, 1}, b, normal),
                eulerFlux({1, {3, 4}, 1}, normal));
  }
  SECTION("what leaves a cell enters the other one") {
    Conserved reversed = hllcFlux(b, a, opposite);
    for (double &value : reversed)
      value = -value;
    requireSame(hllcFlux(a, b, normal), reversed);
  }
  SECTION("only depends on the upwind state when supersonic") {
    const GasState fast = {1, {3, 4}, 1};
    requireSame(hllcFlux(fast, b, normal), eulerFlux(fast, normal));
    requireSame(hllcFlux(b, fast, opposite), eulerFlux(fast, opposite));
  }
  SECTION("nothing crosses a motionless change of density") {
    requireSame(hllcFlux({1, {0, 0}, 1}, {0.1, {0, 0}, 1}, normal),
                {0, normal[0], normal[1], 0});
  }
}

static BoundFaceValue<EulerBoundary> channel(Mesh &mesh, double length) {
  BoundFaceValue<EulerBoundary> res(mesh.topology.numBoundaryFaces());
  for (BoundFaceId id = 0; id < res.size(); id++) {
    const double x =
        mesh.faceBarycenters()(mesh.topology.getBoundFaceToFace()[id], 0);
    res[id] = x < 1e-9            ? EulerBoundary::Inlet
              : x > length - 1e-9 ? EulerBoundary::Outlet
                                  : EulerBoundary::Wall;
  }
  return res;
}

TEST_CASE("An empty channel does not change the flow", "[euler]") {
  Mesh mesh = createCartesianGrid({0, 0}, {2, 1}, {8, 4});
  for (double speed : {0.3, 2.}) {
    const GasState incoming = {1, {speed, 0}, 1 / GAMMA};
    EulerSolver solver(mesh, channel(mesh, 2), incoming);
    REQUIRE(solver.solve(0, 50).steps <= 50);
    for (const GasState &state : solver.states())
      requireSame(state.toConserved(), incoming.toConserved());
  }
}

TEST_CASE("Euler solver rejects", "[euler]") {
  Mesh mesh = createCartesianGrid({0, 0}, {2, 1}, {8, 4});
  const GasState air = {1, {0.5, 0}, 1};
  REQUIRE_THROWS_AS(EulerSolver(mesh, BoundFaceValue<EulerBoundary>(3), air),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(EulerSolver(mesh, channel(mesh, 2), {1, {0.5, 0}, -1}),
                    std::invalid_argument);
  Mesh line = createCartesianGrid({0}, {1}, {4});
  REQUIRE_THROWS_AS(EulerSolver(line, BoundFaceValue<EulerBoundary>(2), air),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(WindTunnel(readContour(AIRFOIL), {.mach = -1, .mesh = {}}),
                    std::invalid_argument);
}

TEST_CASE("Read a contour", "[import]") {
  const Contour contour = readContour(AIRFOIL);
  REQUIRE(contour.size() == 401);
  REQUIRE(contour.front() == contour.back());
  REQUIRE(contour[200] == std::array<double, 2>{0, 0});
  REQUIRE_THROWS_AS(readContour("missing.vtu"), std::runtime_error);
}

TEST_CASE("Mesh around an airfoil", "[mesh]") {
  AirfoilTunnelOptions options;
  for (double angle : {0., 0.1, -0.1}) {
    options.angleOfAttack = angle;
    Mesh mesh = createAirfoilTunnel(readContour(AIRFOIL), options);
    Topology &topology = mesh.topology;
    REQUIRE(topology.numCells() == 100 * options.layers);
    REQUIRE(topology.numBoundaryFaces() == 200);

    // The tunnel without the airfoil, whose surface is about 0.0817
    double volume = 0;
    for (CellId cell : topology.cells()) {
      volume += mesh.cellVolumes()[cell];
      // The normals of a closed cell cancel each other
      double x = 0, y = 0;
      for (FaceId face : topology.getCellFaces(cell)) {
        x += mesh.faceNormal(cell, face).x();
        y += mesh.faceNormal(cell, face).y();
      }
      REQUIRE_THAT(x, WithinAbs(0, 1e-12));
      REQUIRE_THAT(y, WithinAbs(0, 1e-12));
    }
    REQUIRE_THAT(volume, WithinAbs(6 * 3 - 0.0817, 5e-4));
  }
}

TEST_CASE("Mesh around an airfoil rejects", "[mesh]") {
  REQUIRE_THROWS_AS(createAirfoilTunnel({{0, 0}, {1, 0}}),
                    std::invalid_argument);
  // Does not fit
  REQUIRE_THROWS_AS(
      createAirfoilTunnel(readContour(AIRFOIL),
                          {.lower = {0.5, -1.5}, .upper = {4, 1.5}}),
      std::invalid_argument);
  REQUIRE_THROWS_AS(createAirfoilTunnel(readContour(AIRFOIL), {.layers = 0}),
                    std::invalid_argument);
}

static WindTunnel solvedTunnel(double angle, size_t stride, size_t layers) {
  WindTunnelOptions options;
  options.mesh.angleOfAttack = angle * std::numbers::pi / 180;
  options.mesh.stride = stride;
  options.mesh.layers = layers;
  WindTunnel tunnel(readContour(AIRFOIL), options);
  REQUIRE(tunnel.solver.solve(1e-3).converged);
  return tunnel;
}

TEST_CASE("Wind tunnel", "[euler]") {
  WindTunnel straight = solvedTunnel(0, 8, 14);
  // The airfoil is symmetric
  REQUIRE_THAT(straight.forces().lift, WithinAbs(0, 1e-9));

  // Without viscosity the drag is only the error of the scheme, of order 2
  WindTunnel fine = solvedTunnel(0, 4, 28);
  REQUIRE(fine.forces().drag > 0);
  REQUIRE(fine.forces().drag < straight.forces().drag / 3);

  // The nose goes up, so does the airfoil
  WindTunnel up = solvedTunnel(2, 8, 14), down = solvedTunnel(-2, 8, 14);
  REQUIRE_THAT(up.forces().lift, WithinAbs(0.28, 0.03));
  REQUIRE_THAT(up.forces().lift, WithinAbs(-down.forces().lift, 1e-3));
}

TEST_CASE("Continuing a computation keeps the same residual", "[euler]") {
  WindTunnel tunnel = solvedTunnel(0, 16, 7);
  REQUIRE(tunnel.solver.solve(1e-3).steps == 1);
}

TEST_CASE("Evolution of a shock tube", "[euler]") {
  // A wave of the incoming air enters a closed tube: compare with the exact
  // speed of a piston. The gas hits the wall at the end and stops, which sends
  // a shock back.
  const double speed = 1;
  const GasState incoming = {1, {speed, 0}, 1 / GAMMA};
  Mesh mesh = createCartesianGrid({0, 0}, {1, 0.1}, {200, 2});
  BoundFaceValue<EulerBoundary> boundaries = channel(mesh, 1);
  for (BoundFaceId id = 0; id < boundaries.size(); id++)
    if (boundaries[id] == EulerBoundary::Outlet)
      boundaries[id] = EulerBoundary::Wall;
  EulerSolver solver(mesh, boundaries, incoming);
  const double time = 0.5;
  solver.advance(time / 2);
  solver.advance(time / 2);
  REQUIRE_THAT(solver.time(), WithinAbs(time, 1e-14));

  // Mach number of the shock, relative to the gas that arrives:
  // m - 1 / m = (gamma + 1) / 2 * speed
  const double m = (1.2 * speed + std::sqrt(1.44 * speed * speed + 4)) / 2;
  const double pressure =
      incoming.pressure * (1 + 2 * GAMMA / (GAMMA + 1) * (m * m - 1));
  const double density = (GAMMA + 1) * m * m / ((GAMMA - 1) * m * m + 2);
  const double shock = 1 - (m - speed) * time;
  auto centers = mesh.cellBarycenters();
  for (CellId cell : mesh.topology.cells()) {
    const double x = centers(cell, 0);
    if (std::abs(x - shock) < 0.03)
      continue; // the shock is spread over a few cells, with small waves behind
    const GasState &state = solver.states()[cell];
    const bool isBehind = x > shock;
    REQUIRE_THAT(state.pressure,
                 WithinAbs(isBehind ? pressure : incoming.pressure, 0.05));
    // The density is wrong against the wall, a known defect of these schemes
    if (x < 0.95)
      REQUIRE_THAT(state.density, WithinAbs(isBehind ? density : 1, 0.05));
  }
}

TEST_CASE("Wind tunnel at Mach 16", "[euler]") {
  WindTunnelOptions options;
  options.mach = 16;
  options.mesh.stride = 8;
  options.mesh.layers = 14;
  WindTunnel tunnel(readContour(AIRFOIL), options);
  tunnel.solver.advance(6 / options.mach);
  for (const GasState &state : tunnel.solver.states())
    REQUIRE(state.isPhysical());
  // Formula of Rayleigh: pressure where the air is stopped, after a shock
  REQUIRE_THAT(tunnel.stagnationCoefficient(), WithinAbs(1.8364, 0.1));
  // An unstable shock would not be symmetric
  REQUIRE_THAT(tunnel.forces().lift, WithinAbs(0, 1e-6));
}
