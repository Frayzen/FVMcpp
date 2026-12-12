#pragma once

#include "euler/gas.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include "mesh/mesh_items/per_item_value.hpp"
#include <functional>
#include <vector>

enum class EulerBoundary {
  Wall,   // the gas slides along it
  Inlet,  // the gas comes in with the state of the incoming flow
  Outlet, // the gas goes out, at the pressure of the incoming flow
};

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

  const std::vector<GasState> &states() const { return current; }
  const GasState &incoming() const { return incomingState; }

  // Pressure on a boundary face
  double boundaryPressure(BoundFaceId face) const;

  // Values on the cells, for example to export them
  CellArray<double> density() const;
  CellArray<double> pressure() const;
  CellArray<double> velocity() const; // 3 rows, z is 0
  CellArray<double> mach() const;

private:
  struct Face {
    size_t left, right; // right is not used on the boundary
    Vector2 normal;     // unit vector from left to right
    double surface;
    Vector2 toLeft,
        toRight; // from the center of the cells to the one of the face
  };
  struct BoundaryFace : Face {
    EulerBoundary type;
  };
  struct Neighbour {
    size_t cell;
    // What the difference with this neighbour brings to the gradient
    Vector2 weight;
  };
  // Primitive variables: density, velocity (x and y), pressure
  using Gradient = std::array<Vector2, 4>;

  GasState incomingState;
  std::vector<double> volumes;
  std::vector<Face> innerFaces;
  std::vector<BoundaryFace> boundaryFaces; // ordered by BoundFaceId
  std::vector<std::vector<Neighbour>> neighbours;
  std::vector<std::vector<Vector2>> toFaces; // of each cell

  double currentTime = 0;
  double largestChange = 0; // of the density in a step, since the beginning
  std::vector<GasState> current;
  std::vector<Gradient> gradients;
  std::vector<bool> isShocked; // the pressure varies a lot around the cell
  // The flow is so violent there that the reconstruction gives a negative
  // density or pressure: the state is kept constant in the cell for the current
  // step
  std::vector<bool> isFragile;
  std::vector<Conserved> balances; // what comes in each cell
  std::vector<double> timeSteps;   // divided by the volume

  void computeGradients();
  GasState reconstruct(size_t cell, const Vector2 &offset) const;
  Conserved boundaryFlux(const BoundaryFace &face) const;
  void computeBalances();
  // Returns the duration of the step when it is the same for all the cells
  double computeTimeSteps(bool isLocal, double cfl);
  struct Step {
    double change;   // of the density
    double duration; // 0 if each cell has its own
  };
  Step step(bool isLocal, double maxDuration);
  // Store the new states, false if some are not physical
  bool store(const std::vector<GasState> &states);
  template <typename Function>
  CellArray<double> makeArray(size_t rows, Function &&function) const;
};
