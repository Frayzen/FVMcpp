#pragma once

#include "euler/gas.hpp"
#include "mesh/device_mesh.hpp"
#include "utils/memory.hpp"

enum class EulerBoundary {
  Wall,   // the gas slides along it
  Inlet,  // the gas comes in with the state of the incoming flow
  Outlet, // the gas goes out, at the pressure of the incoming flow
};

struct EulerFace {
  ItemIdBaseType left, right; // right is EmptyItem on the boundary
  Vector2 normal;             // unit vector from left to right
  double surface;
  // From the center of the cells to the one of the face
  Vector2 toLeft, toRight;
  EulerBoundary boundary; // only for the boundary faces
};

/*
 * Everything that the kernels of the Euler solver read and write. They capture
 * it by copy, so it only contains views of the device and plain values.
 */
struct EulerData {
  // Primitive variables: density, velocity (x and y), pressure
  using Gradient = Kokkos::Array<Vector2, 4>;

  // Fixed
  GasState incoming;
  DeviceView<double **> volumes;
  DeviceLists<FaceId> cellFaces;
  DeviceView<EulerFace *> faces;
  DeviceLists<CellId> neighbours;
  // What the difference with each neighbour brings to the gradient, in the
  // order of `neighbours`
  DeviceView<Vector2 *> gradientWeights;

  // Overwritten at each step
  DeviceView<Gradient *> gradients;
  DeviceView<bool *> isShocked; // the pressure varies a lot around the cell
  // The flow is so violent there that the reconstruction gives a negative
  // density or pressure: the state is kept constant in the cell for the current
  // step
  DeviceView<bool *> isFragile;
  DeviceView<Conserved *> fluxes; // through each face, from left to right
  DeviceView<double *> timeSteps; // of each cell, divided by the volume

  size_t amountCells() const { return volumes.extent(0); }
  size_t amountFaces() const { return faces.extent(0); }

  KOKKOS_FUNCTION bool isBoundary(const EulerFace &face) const {
    return face.right == EmptyItem;
  }
};
