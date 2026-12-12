#pragma once

#include "mesh/airfoil_tunnel.hpp"
#include <string>

/*
 * Read a closed line from a .vtu file. The file must contain a single cell, a
 * polyline or a polygon, whose z coordinates are ignored.
 *
 * Throws std::runtime_error if the file cannot be read or has another content.
 */
Contour readContour(const std::string &filename);
