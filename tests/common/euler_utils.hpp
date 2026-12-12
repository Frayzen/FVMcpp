#pragma once

#include "euler/wind_tunnel.hpp"
#include "import/contour_reader.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <numbers>
#include <string>

using Catch::Matchers::WithinAbs;

inline const std::string AIRFOIL = MESHES_DIR "/NACA0012_airfoil_contour.vtu";

inline void requireSame(const Conserved &a, const Conserved &b,
                        double margin = 1e-12) {
  for (size_t i = 0; i < a.size(); i++)
    REQUIRE_THAT(a[i], WithinAbs(b[i], margin));
}

// Walls at the top and at the bottom, the gas goes from left to right
inline BoundFaceValue<EulerBoundary> channel(Mesh &mesh, double length) {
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

inline WindTunnel solvedTunnel(double angle, size_t stride, size_t layers) {
  WindTunnelOptions options;
  options.mesh.angleOfAttack = angle * std::numbers::pi / 180;
  options.mesh.stride = stride;
  options.mesh.layers = layers;
  WindTunnel tunnel(readContour(AIRFOIL), options);
  REQUIRE(tunnel.solver.solve(1e-3).converged);
  return tunnel;
}

// A gas arrives at a speed of `speed` against a wall and stops, which sends a
// shock back: exact state behind it. The speed of the sound is 1 in the gas.
struct PistonShock {
  double density, pressure;
  double velocity; // of the shock, away from the wall

  PistonShock(double speed) {
    // Mach number of the shock, relative to the gas that arrives:
    // m - 1 / m = (gamma + 1) / 2 * speed
    const double m = (1.2 * speed + std::sqrt(1.44 * speed * speed + 4)) / 2;
    pressure = (1 + 2 * GAMMA / (GAMMA + 1) * (m * m - 1)) / GAMMA;
    density = (GAMMA + 1) * m * m / ((GAMMA - 1) * m * m + 2);
    velocity = m - speed;
  }
};
