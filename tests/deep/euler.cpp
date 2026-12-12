#include "euler_utils.hpp"
#include <vector>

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

// Average error on the pressure when a gas hits a wall
static double pistonError(double speed, size_t amountCells) {
  const GasState incoming = {1, {speed, 0}, 1 / GAMMA};
  Mesh mesh = createCartesianGrid({0, 0}, {1, 0.1}, {amountCells, 2});
  auto boundaries = channel(mesh, 1);
  for (BoundFaceId id = 0; id < boundaries.size(); id++)
    if (boundaries[id] == EulerBoundary::Outlet)
      boundaries[id] = EulerBoundary::Wall;
  EulerSolver solver(mesh, boundaries, incoming);
  solver.advance(0.5);

  const PistonShock exact(speed);
  const auto states = solver.states();
  const auto centers = mesh.cellBarycenters();
  double error = 0;
  for (CellId cell : mesh.topology.cells()) {
    const bool isBehind = centers(cell, 0) > 1 - 0.5 * exact.velocity;
    error += std::abs(states[cell].pressure -
                      (isBehind ? exact.pressure : incoming.pressure));
  }
  return error / states.size() / exact.pressure;
}

TEST_CASE("A shock gets closer to the exact one on finer meshes", "[euler]") {
  for (double speed : {0.5, 1., 3., 10.}) {
    INFO("speed " << speed);
    const double coarse = pistonError(speed, 50);
    const double medium = pistonError(speed, 200);
    const double fine = pistonError(speed, 800);
    INFO("errors " << coarse << " " << medium << " " << fine);
    CHECK(medium < coarse);
    CHECK(fine < medium);
    // The shock always covers a few cells, so the error is of order 1 at best:
    // 16 times lower. It also depends on where the shock is in its cell.
    CHECK(fine < coarse / 6);
    CHECK(fine < 3e-3);
  }
}

// Pressure coefficient where the air is stopped
static double exactStagnation(double mach) {
  const double m2 = mach * mach;
  double ratio = std::pow(1 + 0.2 * m2, 3.5); // of the pressures
  if (mach > 1) // Rayleigh: there is a shock before
    ratio = std::pow(1.2 * m2, 3.5) * std::pow(6 / (7 * m2 - 1), 2.5);
  return (ratio - 1) / (0.7 * m2);
}

TEST_CASE("The pressure on the nose is the exact one after a shock",
          "[euler]") {
  for (double mach : {2., 4., 8.}) {
    WindTunnelOptions options;
    options.mach = mach;
    WindTunnel tunnel(readContour(AIRFOIL), options);
    tunnel.solver.advance(6 / mach);
    INFO("mach " << mach);
    CHECK_THAT(tunnel.stagnationCoefficient(),
               WithinAbs(exactStagnation(mach), 0.06));
    CHECK_THAT(tunnel.forces().lift, WithinAbs(0, 1e-6));
  }
}

TEST_CASE("The pressure on the nose gets closer to the exact one when subsonic",
          "[euler]") {
  // It is overestimated on coarse meshes, all the more as the air is slow: the
  // gas stops in the few cells that are against the nose
  auto error = [](size_t stride, size_t layers) {
    return solvedTunnel(0, stride, layers).stagnationCoefficient() -
           exactStagnation(0.5);
  };
  const double coarse = error(8, 14), fine = error(4, 28);
  INFO("errors " << coarse << " " << fine);
  CHECK(fine > 0);
  CHECK(fine < coarse / 2);
  CHECK(fine < 0.2);
}

TEST_CASE("Both ways to reach the steady flow agree", "[euler]") {
  WindTunnelOptions options;
  options.mach = 2; // the perturbations leave the tunnel quickly
  options.mesh.stride = 8;
  options.mesh.layers = 14;
  options.mesh.angleOfAttack = 0.05;
  WindTunnel inTime(readContour(AIRFOIL), options);
  inTime.solver.advance(20);
  WindTunnel steady(readContour(AIRFOIL), options);
  steady.solver.solve(1e-5, 5000);
  CHECK_THAT(steady.forces().lift, WithinAbs(inTime.forces().lift, 1e-3));
  CHECK_THAT(steady.forces().drag, WithinAbs(inTime.forces().drag, 1e-3));
}

TEST_CASE("Airfoil meshes of every size and angle are valid", "[mesh]") {
  const Contour contour = readContour(AIRFOIL);
  for (size_t stride : {2, 4, 8, 16})
    for (size_t layers : {1, 5, 20, 60})
      for (double angle : {-0.3, -0.05, 0., 0.15, 0.3}) {
        INFO("stride " << stride << ", layers " << layers << ", angle "
                       << angle);
        AirfoilTunnelOptions options;
        options.stride = stride;
        options.layers = layers;
        options.angleOfAttack = angle;
        Mesh mesh = createAirfoilTunnel(contour, options);
        // Each side of the airfoil has 200 segments
        const size_t around = 2 * ((200 + stride - 1) / stride);
        REQUIRE(mesh.topology.numCells() == around * layers);
        REQUIRE(mesh.topology.numBoundaryFaces() == 2 * around);
        double volume = 0;
        for (double cellVolume : mesh.cellVolumes()) {
          REQUIRE(cellVolume > 0);
          volume += cellVolume;
        }
        // Coarse contours are inside of the airfoil
        REQUIRE_THAT(volume, WithinAbs(18 - 0.0817, 3e-3));
      }
}
