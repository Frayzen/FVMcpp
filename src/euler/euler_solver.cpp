#include "euler_solver.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

/*
 * The kernels are free functions that receive an EulerData: a lambda for the
 * GPU cannot be in a private member function, and would capture `this`, which
 * is on the host.
 *
 * In a kernel, a cell or a face only writes its own values, and never reads the
 * ones that the same kernel writes for another. This is why the fluxes are
 * stored on the faces, and then read by both cells. The result does not depend
 * on the amount of threads, except the residual (the order of the sum changes).
 */

// Fraction of the largest stable time step
static constexpr double CFL = 0.8;
// Between neighbours, a pressure ratio above this is a strong shock
static constexpr double STRONG_RATIO = 2;
// How many times a step is tried again, more carefully each time
static constexpr size_t MAX_ATTEMPTS = 12;

using States = DeviceView<GasState *>;

static void check(bool condition, const std::string &message) {
  if (!condition)
    throw std::invalid_argument("Euler solver: " + message);
}

// ---------------------------------------------------------------- Geometry

static KOKKOS_FUNCTION Vector2 between(const DeviceView<double **> &from,
                                       size_t fromItem,
                                       const DeviceView<double **> &to,
                                       size_t toItem) {
  return {to(toItem, 0) - from(fromItem, 0), to(toItem, 1) - from(fromItem, 1)};
}

static DeviceView<EulerFace *>
makeFaces(const DeviceMesh &mesh,
          const DeviceView<EulerBoundary **> &boundaries) {
  DeviceView<EulerFace *> res("eulerFaces", mesh.faceCells.extent(0));
  Kokkos::parallel_for(
      "Euler::faces", res.extent(0), KOKKOS_LAMBDA(const size_t id) {
        EulerFace face;
        face.left = mesh.faceCells(id, 0);
        face.right = mesh.faceCells(id, 1);
        face.surface = mesh.faceSurfaces(id, 0);
        face.normal = {mesh.faceNormals(id, 0) / face.surface,
                       mesh.faceNormals(id, 1) / face.surface};
        face.toLeft =
            between(mesh.cellBarycenters, face.left, mesh.faceBarycenters, id);
        if (mesh.isBoundary(id)) {
          face.toRight = {0, 0};
          const size_t boundary = mesh.faceToBoundary(id, 0);
          face.boundary = boundaries(boundary, 0);
        } else {
          face.toRight = between(mesh.cellBarycenters, face.right,
                                 mesh.faceBarycenters, id);
          face.boundary = EulerBoundary::Wall; // not used
        }
        res(id) = face;
      });
  return res;
}

// Gradient of the linear function that is the closest to the values of the
// neighbours (least squares). It is exact for a linear function, whatever the
// shape of the cells is.
static DeviceView<Vector2 *> makeGradientWeights(const DeviceMesh &mesh) {
  const DeviceLists<CellId> neighbours = mesh.cellNeighbours;
  const DeviceView<double **> centers = mesh.cellBarycenters;
  DeviceView<Vector2 *> res("gradientWeights", neighbours.data.extent(0));
  Kokkos::parallel_for(
      "Euler::gradientWeights", centers.extent(0),
      KOKKOS_LAMBDA(const size_t cell) {
        const size_t begin = neighbours.begin(cell);
        const size_t end = neighbours.end(cell);
        double xx = 0, xy = 0, yy = 0;
        for (size_t i = begin; i < end; i++) {
          const Vector2 offset =
              between(centers, cell, centers, neighbours.id(i));
          const double weight = 1 / dot(offset, offset);
          xx += weight * offset[0] * offset[0];
          xy += weight * offset[0] * offset[1];
          yy += weight * offset[1] * offset[1];
        }
        const double determinant = xx * yy - xy * xy;
        // Neighbours in a single direction: the state stays constant in the
        // cell
        const bool isDefined = determinant > 1e-10 * (xx + yy) * (xx + yy);
        for (size_t i = begin; i < end; i++) {
          const Vector2 offset =
              between(centers, cell, centers, neighbours.id(i));
          const double scale =
              isDefined ? 1 / (determinant * dot(offset, offset)) : 0;
          res(i) = {scale * (yy * offset[0] - xy * offset[1]),
                    scale * (xx * offset[1] - xy * offset[0])};
        }
      });
  return res;
}

// ---------------------------------------------------------------- Fluxes

static KOKKOS_FUNCTION Kokkos::Array<double, 4> toArray(const GasState &state) {
  return {state.density, state.velocity[0], state.velocity[1], state.pressure};
}

static KOKKOS_FUNCTION void computeGradient(const EulerData &data,
                                            const States &states, size_t cell) {
  const double sound = data.incoming.soundSpeed();
  const Kokkos::Array<double, 4> reference = {data.incoming.density, sound,
                                              sound, data.incoming.pressure};
  const Kokkos::Array<double, 4> values = toArray(states(cell));
  EulerData::Gradient gradient = {};
  Kokkos::Array<double, 4> lowest = values, highest = values;
  for (size_t i = data.neighbours.begin(cell); i < data.neighbours.end(cell);
       i++) {
    const Vector2 weight = data.gradientWeights(i);
    const Kokkos::Array<double, 4> others =
        toArray(states(data.neighbours.id(i)));
    for (size_t v = 0; v < 4; v++) {
      const double difference = others[v] - values[v];
      gradient[v][0] += weight[0] * difference;
      gradient[v][1] += weight[1] * difference;
      lowest[v] = Kokkos::min(lowest[v], others[v]);
      highest[v] = Kokkos::max(highest[v], others[v]);
    }
  }
  data.isShocked(cell) = highest[3] > STRONG_RATIO * lowest[3];
  if (data.isFragile(cell)) {
    data.gradients(cell) = {};
    return;
  }
  // Limiter of Venkatakrishnan: reduce the gradient when it would create values
  // out of the range of the neighbours, which makes the shocks oscillate. The
  // variations that are negligible at the scale of the cell are ignored,
  // otherwise the limiter never settles and the flow does not converge.
  const double size = 5 * Kokkos::sqrt(data.volumes(cell, 0));
  for (size_t v = 0; v < 4; v++) {
    const double negligible = size * size * size * reference[v] * reference[v];
    double limiter = 1;
    for (size_t i = data.cellFaces.begin(cell); i < data.cellFaces.end(cell);
         i++) {
      const EulerFace &face = data.faces(data.cellFaces.id(i));
      const double change =
          dot(gradient[v], face.left == cell ? face.toLeft : face.toRight);
      if (Kokkos::abs(change) < 1e-14 * reference[v])
        continue;
      const double allowed = (change > 0 ? highest[v] : lowest[v]) - values[v];
      const double squared = allowed * allowed + negligible;
      limiter = Kokkos::min(
          limiter, (squared + 2 * change * allowed) /
                       (squared + 2 * change * change + change * allowed));
    }
    gradient[v][0] *= limiter;
    gradient[v][1] *= limiter;
  }
  data.gradients(cell) = gradient;
}

static void computeGradients(const EulerData &data, const States &states) {
  Kokkos::parallel_for(
      "Euler::gradients", data.amountCells(), KOKKOS_LAMBDA(const size_t cell) {
        computeGradient(data, states, cell);
      });
}

static KOKKOS_FUNCTION GasState reconstruct(const EulerData &data,
                                            const States &states, size_t cell,
                                            const Vector2 &offset) {
  const EulerData::Gradient &gradient = data.gradients(cell);
  GasState res = states(cell);
  res.density += dot(gradient[0], offset);
  res.velocity[0] += dot(gradient[1], offset);
  res.velocity[1] += dot(gradient[2], offset);
  res.pressure += dot(gradient[3], offset);
  return res.isPhysical() ? res : states(cell);
}

// Pressure of the gas against a wall, that stops its normal velocity. It is the
// one between the gas and its own reflection. Using the pressure inside of the
// cell instead is only correct when the gas already slides along the wall: when
// it is faster than the sound, it would go through without being stopped.
static KOKKOS_FUNCTION double wallPressure(const GasState &inside,
                                           const Vector2 &normal) {
  const double normalVelocity = dot(inside.velocity, normal);
  GasState reflection = inside;
  for (size_t d = 0; d < 2; d++)
    reflection.velocity[d] -= 2 * normalVelocity * normal[d];
  const Conserved flux = hllcFlux(inside, reflection, normal);
  return flux[1] * normal[0] + flux[2] * normal[1];
}

static KOKKOS_FUNCTION Conserved outletFlux(const EulerData &data,
                                            const GasState &inside,
                                            const Vector2 &normal) {
  // Faster than the sound, nothing can come back from outside
  if (dot(inside.velocity, normal) >= inside.soundSpeed())
    return eulerFlux(inside, normal);
  // The pressure is imposed. The entropy and the outgoing wave come from the
  // inside.
  GasState outside = inside;
  outside.pressure = data.incoming.pressure;
  outside.density = inside.density *
                    Kokkos::pow(outside.pressure / inside.pressure, 1 / GAMMA);
  const double change =
      2 / (GAMMA - 1) * (inside.soundSpeed() - outside.soundSpeed());
  outside.velocity[0] += change * normal[0];
  outside.velocity[1] += change * normal[1];
  return eulerFlux(outside, normal);
}

static KOKKOS_FUNCTION Conserved boundaryFlux(const EulerData &data,
                                              const States &states,
                                              const EulerFace &face) {
  const GasState inside = reconstruct(data, states, face.left, face.toLeft);
  switch (face.boundary) {
  case EulerBoundary::Wall: {
    // Nothing goes through, only the pressure remains
    const double pressure = wallPressure(inside, face.normal);
    return {0, pressure * face.normal[0], pressure * face.normal[1], 0};
  }
  case EulerBoundary::Inlet:
    return hllcFlux(inside, data.incoming, face.normal);
  case EulerBoundary::Outlet:
    return outletFlux(data, inside, face.normal);
  }
  Kokkos::abort("Unknown boundary condition");
  return {};
}

static KOKKOS_FUNCTION Conserved innerFlux(const EulerData &data,
                                           const States &states,
                                           const EulerFace &face) {
  const GasState left = reconstruct(data, states, face.left, face.toLeft);
  const GasState right = reconstruct(data, states, face.right, face.toRight);
  return data.isShocked(face.left) || data.isShocked(face.right)
             ? hllFlux(left, right, face.normal)
             : hllcFlux(left, right, face.normal);
}

static void computeFluxes(const EulerData &data, const States &states) {
  computeGradients(data, states);
  Kokkos::parallel_for(
      "Euler::fluxes", data.amountFaces(), KOKKOS_LAMBDA(const size_t id) {
        const EulerFace &face = data.faces(id);
        data.fluxes(id) = data.isBoundary(face)
                              ? boundaryFlux(data, states, face)
                              : innerFlux(data, states, face);
      });
}

// ---------------------------------------------------------------- Steps

// Speed at which the information leaves the cell, through all its faces
static KOKKOS_FUNCTION double leavingSpeed(const EulerData &data,
                                           const GasState &state, size_t cell) {
  double res = 0;
  for (size_t i = data.cellFaces.begin(cell); i < data.cellFaces.end(cell);
       i++) {
    const EulerFace &face = data.faces(data.cellFaces.id(i));
    res += face.surface / 2 *
           (Kokkos::abs(dot(state.velocity, face.normal)) + state.soundSpeed());
  }
  return res;
}

// Each cell uses its own time step
static void setLocalTimeSteps(const EulerData &data, const States &states,
                              double cfl) {
  Kokkos::parallel_for(
      "Euler::localTimeSteps", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell) {
        data.timeSteps(cell) = cfl / leavingSpeed(data, states(cell), cell);
      });
}

// Every cell uses the same one, that is returned
static double setGlobalTimeStep(const EulerData &data, const States &states,
                                double cfl, double maxDuration) {
  double stable = 0;
  Kokkos::parallel_reduce(
      "Euler::stableTimeStep", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell, double &shortest) {
        shortest =
            Kokkos::min(shortest, cfl * data.volumes(cell, 0) /
                                      leavingSpeed(data, states(cell), cell));
      },
      Kokkos::Min<double>(stable));
  const double duration = std::min(stable, maxDuration);
  Kokkos::parallel_for(
      "Euler::globalTimeStep", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell) {
        data.timeSteps(cell) = duration / data.volumes(cell, 0);
      });
  return duration;
}

// The cell after its time step, from what goes through its faces
static KOKKOS_FUNCTION Conserved advanceCell(const EulerData &data,
                                             const GasState &state,
                                             size_t cell) {
  Conserved entering = {0, 0, 0, 0};
  for (size_t i = data.cellFaces.begin(cell); i < data.cellFaces.end(cell);
       i++) {
    const size_t id = data.cellFaces.id(i);
    const EulerFace &face = data.faces(id);
    // The flux goes from left to right
    const double scale = face.left == cell ? -face.surface : face.surface;
    for (size_t v = 0; v < 4; v++)
      entering[v] += scale * data.fluxes(id)[v];
  }
  Conserved res = state.toConserved();
  for (size_t v = 0; v < 4; v++)
    res[v] += data.timeSteps(cell) * entering[v];
  return res;
}

static void advanceFully(const EulerData &data, const States &from,
                         const States &to) {
  Kokkos::parallel_for(
      "Euler::advance", data.amountCells(), KOKKOS_LAMBDA(const size_t cell) {
        to(cell) = GasState::fromConserved(advanceCell(data, from(cell), cell));
      });
}

// Average of the beginning and of the next step of `middle`. Returns the sum of
// the squared changes of density.
static double averageWithNext(const EulerData &data, const States &beginning,
                              const States &middle, const States &to) {
  double change = 0;
  Kokkos::parallel_reduce(
      "Euler::average", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell, double &sum) {
        const Conserved before = beginning(cell).toConserved();
        Conserved after = advanceCell(data, middle(cell), cell);
        for (size_t v = 0; v < 4; v++)
          after[v] = (before[v] + after[v]) / 2;
        to(cell) = GasState::fromConserved(after);
        sum += (after[0] - before[0]) * (after[0] - before[0]);
      },
      change);
  return change;
}

// False if some states are not physical. These cells and the ones around are
// then marked as fragile.
static bool checkStates(const EulerData &data, const States &states) {
  size_t amount = 0;
  Kokkos::parallel_reduce(
      "Euler::countNotPhysical", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell, size_t &sum) {
        if (!states(cell).isPhysical())
          sum++;
      },
      amount);
  if (amount == 0)
    return true;
  Kokkos::parallel_for(
      "Euler::markFragile", data.amountCells(),
      KOKKOS_LAMBDA(const size_t cell) {
        bool isFragile = !states(cell).isPhysical();
        for (size_t i = data.neighbours.begin(cell);
             i < data.neighbours.end(cell); i++)
          isFragile = isFragile || !states(data.neighbours.id(i)).isPhysical();
        // Keep the ones of the previous attempts
        if (isFragile)
          data.isFragile(cell) = true;
      });
  return false;
}

EulerSolver::Step EulerSolver::step(bool isLocal, double maxDuration) {
  Kokkos::deep_copy(data.isFragile, false);
  double cfl = CFL;
  for (size_t attempt = 0; attempt < MAX_ATTEMPTS; attempt++) {
    // First only lower the precision around the cells that fail, then the time
    // step as well
    if (attempt > 1)
      cfl /= 2;
    double duration = 0;
    if (isLocal)
      setLocalTimeSteps(data, current, cfl);
    else
      duration = setGlobalTimeStep(data, current, cfl, maxDuration);

    // Runge-Kutta of order 2 (Heun): average of the beginning and of 2 steps
    computeFluxes(data, current);
    advanceFully(data, current, middle);
    if (!checkStates(data, middle))
      continue;
    computeFluxes(data, middle);
    const double change = averageWithNext(data, current, middle, next);
    if (!checkStates(data, next))
      continue;
    std::swap(current, next);
    return {std::sqrt(change / data.amountCells()) / data.incoming.density,
            duration};
  }
  // `current` was not changed
  throw std::runtime_error(
      "Euler solver: the computation diverged, the density "
      "or the pressure becomes negative");
}

// ---------------------------------------------------------------- Solver

EulerSolver::EulerSolver(Mesh &mesh,
                         const BoundFaceValue<EulerBoundary> &boundaries,
                         const GasState &incoming) {
  check(mesh.dimension() == 2, "the mesh must be in 2D");
  check(boundaries.size() == mesh.topology.numBoundaryFaces(),
        "there must be one condition per boundary face");
  check(incoming.isPhysical(), "the incoming density and pressure must be "
                               "positive");

  const DeviceMesh deviceMesh =
      mesh.onDevice(MeshCellNeighbours | MeshBoundaryFaces | MeshCellVolumes |
                    MeshFaceSurfaces | MeshCellBarycenters |
                    MeshFaceBarycenters | MeshFaceNormals);
  const size_t amountCells = mesh.topology.numCells();
  const size_t amountFaces = mesh.topology.numFaces();
  data.incoming = incoming;
  data.volumes = deviceMesh.cellVolumes;
  data.cellFaces = deviceMesh.cellFaces;
  data.faces = makeFaces(deviceMesh, toDevice(boundaries.data));
  data.neighbours = deviceMesh.cellNeighbours;
  data.gradientWeights = makeGradientWeights(deviceMesh);
  data.gradients = DeviceView<EulerData::Gradient *>("gradients", amountCells);
  data.isShocked = DeviceView<bool *>("isShocked", amountCells);
  data.isFragile = DeviceView<bool *>("isFragile", amountCells);
  data.fluxes = DeviceView<Conserved *>("fluxes", amountFaces);
  data.timeSteps = DeviceView<double *>("timeSteps", amountCells);

  boundaryToFace = deviceMesh.boundaryToFace;
  current = States("current", amountCells);
  middle = States("middle", amountCells);
  next = States("next", amountCells);
  Kokkos::deep_copy(current, incoming);
}

size_t EulerSolver::advance(double duration) {
  check(duration >= 0 && std::isfinite(duration),
        "the duration must be positive");
  size_t steps = 0;
  double remaining = duration;
  // What is left because of the rounding errors is not a step
  while (remaining > 1e-12 * duration) {
    remaining -= step(false, remaining).duration;
    steps++;
  }
  currentTime += duration;
  return steps;
}

EulerSolver::Result
EulerSolver::solve(double tolerance, size_t maxSteps,
                   const std::function<void(size_t, double)> &onStep) {
  Result res = {0, 0, false};
  while (res.steps < maxSteps && !res.converged) {
    const double change = step(true, 0).change;
    res.steps++;
    largestChange = std::max(largestChange, change);
    // Below this, there are only rounding errors
    res.residual = change < 1e-14 ? 0 : change / largestChange;
    res.converged = res.residual < tolerance;
    if (onStep)
      onStep(res.steps, res.residual);
  }
  return res;
}

// ---------------------------------------------------------------- Results

static DeviceView<double **>
computeBoundaryPressures(const EulerData &data, const States &states,
                         const DeviceView<FaceId **> &boundaryToFace) {
  DeviceView<double **> res("boundaryPressures", boundaryToFace.extent(0), 1);
  computeGradients(data, states);
  Kokkos::parallel_for(
      "Euler::boundaryPressures", res.extent(0),
      KOKKOS_LAMBDA(const size_t boundary) {
        const size_t id = boundaryToFace(boundary, 0);
        const EulerFace &face = data.faces(id);
        const GasState inside =
            reconstruct(data, states, face.left, face.toLeft);
        res(boundary, 0) = face.boundary == EulerBoundary::Wall
                               ? wallPressure(inside, face.normal)
                               : inside.pressure;
      });
  return res;
}

BoundFaceValue<double> EulerSolver::boundaryPressures() const {
  // The gradients of the last step are the ones of its middle, not of its end
  Kokkos::deep_copy(data.isFragile, false);
  return toHost(computeBoundaryPressures(data, current, boundaryToFace));
}

std::vector<GasState> EulerSolver::states() const {
  const HostView<GasState *> values = toHost(current);
  return std::vector<GasState>(values.data(), values.data() + values.size());
}

template <typename Function>
CellArray<double> EulerSolver::makeArray(size_t rows,
                                         Function &&function) const {
  const HostView<GasState *> values = toHost(current);
  CellArray<double> res(values.size(), rows);
  for (size_t cell = 0; cell < values.size(); cell++)
    for (size_t row = 0; row < rows; row++)
      res(cell, row) = function(values(cell), row);
  return res;
}

CellArray<double> EulerSolver::density() const {
  return makeArray(1, [](const GasState &s, size_t) { return s.density; });
}
CellArray<double> EulerSolver::pressure() const {
  return makeArray(1, [](const GasState &s, size_t) { return s.pressure; });
}
CellArray<double> EulerSolver::velocity() const {
  return makeArray(3, [](const GasState &s, size_t row) {
    return row < 2 ? s.velocity[row] : 0;
  });
}
CellArray<double> EulerSolver::mach() const {
  return makeArray(1, [](const GasState &s, size_t) { return s.mach(); });
}
