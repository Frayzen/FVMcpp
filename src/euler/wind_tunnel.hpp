#pragma once

#include "euler/euler_solver.hpp"
#include "mesh/airfoil_tunnel.hpp"

struct WindTunnelOptions {
  // Speed of the incoming air, relative to the one of the sound
  double mach = 0.5;
  // Size of the tunnel, precision of the mesh, angle of the airfoil
  AirfoilTunnelOptions mesh;
};

/*
 * Airfoil in a wind tunnel: the air comes from the left and leaves on the
 * right. The airfoil, the floor and the ceiling are walls.
 *
 *   WindTunnel tunnel(readContour("airfoil.vtu"), {.mach = 0.5});
 *   tunnel.solver.solve();
 *   tunnel.forces().lift;
 *
 * The values have no unit: the density and the speed of the sound are 1 in the
 * incoming air.
 */
class WindTunnel {
public:
  Mesh mesh;
  EulerSolver solver;

  WindTunnel(const Contour &airfoil, const WindTunnelOptions &options = {});

  // Force on the airfoil by unit of depth, divided by the dynamic pressure of
  // the incoming air and by the chord: these are the usual lift and drag
  // coefficients. There is no viscosity, so no friction in the drag.
  struct Forces {
    double lift;
    double drag;
  };
  Forces forces();

  // (p - incoming p) / dynamic pressure, on each cell
  CellArray<double> pressureCoefficient() const;
  // Largest one on the surface of the airfoil, reached where the air is stopped
  double stagnationCoefficient() const;

private:
  double chord;
  std::vector<BoundFaceId> airfoilFaces;

  double toCoefficient(double pressure) const;
};
