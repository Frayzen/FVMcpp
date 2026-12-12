#pragma once

#include "euler/euler_data.hpp"
#include "euler/gas.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include "mesh/mesh_items/per_item_value.hpp"
#include <functional>
#include <vector>

/*
 * 2D flow of a gas without viscosity nor heat conduction, described by the
 * Euler equations.
 *
 * - `advance` computes its evolution in time, with the same time step
 * everywhere.
 * - `solve` only looks for the steady flow. Each cell uses its own time step to
 *   get there faster, so *the intermediate states have no meaning*.
 *
 * The state is constant in each cell, with a limited linear reconstruction (2nd
 * order where the flow is smooth) and the HLLC flux, replaced by HLL around the
 * strong shocks.
 *
 * Everything is computed by kernels. The functions that return values copy them
 * from the device, so avoid calling them at each step.
 *
 * This does not use the equations of the `equation` folder, that must be
 * linear.
 */
class EulerSolver {
public:
  // Starts with the incoming flow everywhere. Throws std::invalid_argument if
  // the mesh is not in 2D, if a boundary face has no condition or if the
  // incoming flow is not physical.
  EulerSolver(Mesh &mesh, const BoundFaceValue<EulerBoundary> &boundaries,
              const GasState &incoming);

  // A copy would share the same arrays, and both would overwrite them
  EulerSolver(const EulerSolver &) = delete;
  EulerSolver &operator=(const EulerSolver &) = delete;
  EulerSolver(EulerSolver &&) = default;
  EulerSolver &operator=(EulerSolver &&) = default;

  // Advance by exactly this duration and return the amount of steps. Throws
  // std::runtime_error if the computation diverges.
  size_t advance(double duration);
  // Total duration given to `advance`
  double time() const { return currentTime; }

  struct Result {
    size_t steps;
    // Change of the density at the last step, relative to the largest one
    // since the solver was created
    double residual;
    bool converged;
  };

  // Advance until the residual is lower than the tolerance. `onStep` is called
  // after each step, with its number and the residual. Throws
  // std::runtime_error if the computation diverges.
  Result solve(double tolerance = 1e-4, size_t maxSteps = 20000,
               const std::function<void(size_t, double)> &onStep = nullptr);

  // State of each cell
  std::vector<GasState> states() const;
  const GasState &incoming() const { return data.incoming; }

  // Pressure on each boundary face
  BoundFaceValue<double> boundaryPressures() const;

  // Values on the cells, for example to export them
  CellArray<double> density() const;
  CellArray<double> pressure() const;
  CellArray<double> velocity() const; // 3 rows, z is 0
  CellArray<double> mach() const;

private:
  EulerData data;
  DeviceView<FaceId **> boundaryToFace;
  // States at the beginning of the step, after its first half and at its end
  DeviceView<GasState *> current, middle, next;
  double currentTime = 0;
  double largestChange = 0; // of the density in a step, since the beginning

  struct Step {
    double change;   // of the density
    double duration; // 0 if each cell has its own
  };
  Step step(bool isLocal, double maxDuration);
  template <typename Function>
  CellArray<double> makeArray(size_t rows, Function &&function) const;
};
