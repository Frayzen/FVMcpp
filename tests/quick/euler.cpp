#include "euler_utils.hpp"
#include <stdexcept>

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

TEST_CASE("A gas state that is not physical", "[euler]") {
  REQUIRE(GasState{1, {0, 0}, 1}.isPhysical());
  REQUIRE_FALSE(GasState{0, {0, 0}, 1}.isPhysical());
  REQUIRE_FALSE(GasState{1, {0, 0}, -1}.isPhysical());
  REQUIRE_FALSE(GasState{NAN, {0, 0}, 1}.isPhysical());
  REQUIRE_FALSE(GasState{1, {INFINITY, 0}, 1}.isPhysical());
  REQUIRE_FALSE(GasState{1, {0, NAN}, 1}.isPhysical());
}

TEST_CASE("The fluxes do not depend on the orientation", "[euler]") {
  auto rotate = [](const Vector2 &v, double angle) -> Vector2 {
    return {std::cos(angle) * v[0] - std::sin(angle) * v[1],
            std::sin(angle) * v[0] + std::cos(angle) * v[1]};
  };
  const GasState a = {1, {0.3, 0.2}, 1}, b = {0.4, {-0.1, 0.5}, 0.3};
  for (auto flux : {hllFlux, hllcFlux}) {
    const Conserved expected = flux(a, b, {1, 0});
    for (double angle : {0.5, 1.7, 3., 5.}) {
      const Conserved res = flux({a.density, rotate(a.velocity, angle), 1},
                                 {b.density, rotate(b.velocity, angle), 0.3},
                                 rotate({1, 0}, angle));
      const Vector2 momentum = rotate({expected[1], expected[2]}, angle);
      requireSame(res, {expected[0], momentum[0], momentum[1], expected[3]});
    }
  }
}

TEST_CASE("HLLC keeps the isolated waves", "[euler]") {
  const Vector2 normal = {1, 0};
  SECTION("a motionless shock") {
    for (double mach : {1.1, 2., 5., 20.}) {
      const GasState before = {1, {mach, 0.3}, 1 / GAMMA};
      const double density =
          (GAMMA + 1) * mach * mach / ((GAMMA - 1) * mach * mach + 2);
      const GasState after = {
          density,
          {mach / density, 0.3},
          (1 + 2 * GAMMA / (GAMMA + 1) * (mach * mach - 1)) / GAMMA};
      const Conserved expected = eulerFlux(before, normal);
      requireSame(eulerFlux(after, normal), expected, 1e-11 * expected[3]);
      requireSame(hllcFlux(before, after, normal), expected,
                  1e-11 * expected[3]);
    }
  }
  SECTION("a moving change of density and of tangential speed") {
    const GasState left = {1, {0.2, 0.7}, 1}, right = {0.1, {0.2, -0.4}, 1};
    requireSame(hllcFlux(left, right, normal), eulerFlux(left, normal));
    requireSame(hllcFlux(right, left, {-1, 0}), eulerFlux(left, {-1, 0}));
  }
}

TEST_CASE("Only the pressure acts on a wall", "[euler]") {
  // The state on the other side of a wall has the opposite normal velocity
  const GasState gas = {1.3, {0.4, 0.2}, 0.9},
                 mirrored = {1.3, {-0.4, 0.2}, 0.9};
  for (auto flux : {hllFlux, hllcFlux}) {
    const Conserved res = flux(gas, mirrored, {1, 0});
    REQUIRE_THAT(res[0], WithinAbs(0, 1e-12));
    REQUIRE(res[1] > gas.pressure); // the gas is compressed
    REQUIRE_THAT(res[3], WithinAbs(0, 1e-12));
  }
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

  const PistonShock exact(speed);
  const double shock = 1 - exact.velocity * time;
  auto centers = mesh.cellBarycenters();
  const std::vector<GasState> states = solver.states();
  for (CellId cell : mesh.topology.cells()) {
    const double x = centers(cell, 0);
    if (std::abs(x - shock) < 0.03)
      continue; // the shock is spread over a few cells, with small waves behind
    const GasState &state = states[cell];
    const bool isBehind = x > shock;
    REQUIRE_THAT(
        state.pressure,
        WithinAbs(isBehind ? exact.pressure : incoming.pressure, 0.05));
    // The density is wrong against the wall, a known defect of these schemes
    if (x < 0.95)
      REQUIRE_THAT(state.density,
                   WithinAbs(isBehind ? exact.density : 1, 0.05));
  }
}

// A piston at the right of a closed tube, along x or along y
static std::vector<GasState> runTube(bool isAlongX) {
  const double speed = 0.8;
  Mesh mesh = isAlongX ? createCartesianGrid({0, 0}, {1, 0.1}, {40, 4})
                       : createCartesianGrid({0, 0}, {0.1, 1}, {4, 40});
  BoundFaceValue<EulerBoundary> boundaries(mesh.topology.numBoundaryFaces());
  for (BoundFaceId id = 0; id < boundaries.size(); id++) {
    const FaceId face = mesh.topology.getBoundFaceToFace()[id];
    boundaries[id] = mesh.faceBarycenters()(face, isAlongX ? 0 : 1) < 1e-9
                         ? EulerBoundary::Inlet
                         : EulerBoundary::Wall;
  }
  const Vector2 velocity = {isAlongX ? speed : 0, isAlongX ? 0 : speed};
  EulerSolver solver(mesh, boundaries, {1, velocity, 1 / GAMMA});
  solver.advance(0.4);
  return solver.states();
}

TEST_CASE("The flow does not depend on the direction of the tube", "[euler]") {
  const auto alongX = runTube(true), alongY = runTube(false);
  for (size_t along = 0; along < 40; along++)
    for (size_t across = 0; across < 4; across++) {
      // The cells are numbered along y first
      const GasState &a = alongX[along * 4 + across];
      const GasState &b = alongY[across * 40 + along];
      requireSame({a.density, a.velocity[0], a.velocity[1], a.pressure},
                  {b.density, b.velocity[1], b.velocity[0], b.pressure}, 1e-10);
    }
}

TEST_CASE("A closed box keeps its mass and its energy", "[euler]") {
  Mesh mesh = createCartesianGrid({0, 0}, {2, 1}, {20, 10});
  BoundFaceValue<EulerBoundary> walls(mesh.topology.numBoundaryFaces());
  for (BoundFaceId id = 0; id < walls.size(); id++)
    walls[id] = EulerBoundary::Wall;
  const GasState initial = {1, {0.5, 0.2}, 1 / GAMMA};
  EulerSolver solver(mesh, walls, initial);
  REQUIRE(solver.advance(1) > 1);

  double mass = 0, energy = 0, change = 0;
  for (const GasState &state : solver.states()) {
    mass += state.density * 0.01; // the volume of a cell
    energy += state.energy() * 0.01;
    change = std::max(change, std::abs(state.density - 1));
  }
  REQUIRE_THAT(mass, WithinAbs(2, 1e-12));
  REQUIRE_THAT(energy, WithinAbs(2 * initial.energy(), 1e-12));
  // Something did happen
  REQUIRE(change > 0.1);
}

TEST_CASE("The exported values are the ones of the states", "[euler]") {
  WindTunnelOptions options;
  options.mesh.stride = 16;
  options.mesh.layers = 7;
  WindTunnel tunnel(readContour(AIRFOIL), options);
  tunnel.solver.advance(0.2);
  const auto states = tunnel.solver.states();
  const auto density = tunnel.solver.density(), mach = tunnel.solver.mach();
  const auto pressure = tunnel.solver.pressure();
  const auto velocity = tunnel.solver.velocity();
  REQUIRE(states.size() == tunnel.mesh.topology.numCells());
  REQUIRE(velocity.getItemSize() == 3);
  for (CellId cell : tunnel.mesh.topology.cells()) {
    const GasState &state = states[cell];
    REQUIRE(density(cell, 0) == state.density);
    REQUIRE(pressure(cell, 0) == state.pressure);
    REQUIRE(velocity(cell, 0) == state.velocity[0]);
    REQUIRE(velocity(cell, 1) == state.velocity[1]);
    REQUIRE(velocity(cell, 2) == 0);
    REQUIRE_THAT(mach(cell, 0), WithinAbs(state.mach(), 1e-14));
  }
}
