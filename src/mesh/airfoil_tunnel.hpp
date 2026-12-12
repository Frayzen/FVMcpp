#pragma once

#include "mesh/mesh.hpp"
#include <array>
#include <vector>

// Closed 2D line, the last point is linked to the first one
using Contour = std::vector<std::array<double, 2>>;

struct AirfoilTunnelOptions {
  // Corners of the tunnel. The contour keeps the coordinates it is given with.
  std::array<double, 2> lower = {-2, -1.5};
  std::array<double, 2> upper = {4, 1.5};
  // Amount of cells between the airfoil and the walls of the tunnel
  size_t layers = 28;
  // Only use one point of the contour out of `stride`: there is one cell of
  // each layer per point that is kept
  size_t stride = 4;
  // Angle in radians by which the airfoil is turned around the middle of its
  // chord. The nose goes up when it is positive.
  double angleOfAttack = 0;
};

/*
 * 2D mesh of the air around an airfoil, inside of a rectangular tunnel.
 *
 * The cells are quadrilaterals in closed layers around the airfoil (O-grid).
 * The layers are the ellipses around a flat plate, for which the cells are
 * almost squares, deformed to match the airfoil on one side and the tunnel on
 * the other.
 *
 * Throws std::invalid_argument if the contour is not made of an upper and a
 * lower side that both go from the leftmost point to the rightmost one, or if
 * it does not fit in the tunnel.
 */
Mesh createAirfoilTunnel(Contour contour,
                         const AirfoilTunnelOptions &options = {});
