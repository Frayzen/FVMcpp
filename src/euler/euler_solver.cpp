#include "euler_solver.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// Fraction of the largest stable time step
static constexpr double CFL = 0.8;

// Between neighbours, a pressure ratio above this is a strong shock
static constexpr double STRONG_RATIO = 2;
// How many times a step is tried again, more carefully each time
static constexpr size_t MAX_ATTEMPTS = 12;

static void check(bool condition, const std::string &message) {
  if (!condition)
    throw std::invalid_argument("Euler solver: " + message);
}

static std::array<double, 4> toArray(const GasState &state) {
  return {state.density, state.velocity[0], state.velocity[1], state.pressure};
}

EulerSolver::EulerSolver(Mesh &mesh,
                         const BoundFaceValue<EulerBoundary> &boundaries,
                         const GasState &incoming)
    : incomingState(incoming) {
  Topology &topology = mesh.topology;
  check(mesh.dimension() == 2, "the mesh must be in 2D");
  check(boundaries.size() == topology.numBoundaryFaces(),
        "there must be one condition per boundary face");
  check(incoming.isPhysical(), "the incoming density and pressure must be "
                               "positive");

  const size_t amountCells = topology.numCells();
  const auto cellCenters = mesh.cellBarycenters();
  const auto faceCenters = mesh.faceBarycenters();
  const auto surfaces = mesh.faceSurfaces();
  const auto cellVolumes = mesh.cellVolumes();
  auto between = [](const auto &from, const auto &to) -> Vector2 {
    return {to[0] - from[0], to[1] - from[1]};
  };

  toFaces.resize(amountCells);
  for (CellId cell : topology.cells()) {
    volumes.push_back(cellVolumes[cell]);
    for (FaceId face : topology.getCellFaces(cell))
      toFaces[cell].push_back(between(cellCenters[cell], faceCenters[face]));
  }

  auto makeFace = [&](FaceId id) {
    auto cells = topology.getFaceCells(id);
    Face face;
    face.left = cells[0];
    face.right = cells.size == 2 ? cells[1] : cells[0];
    face.surface = surfaces[id];
    const Coord normal = mesh.faceNormal(cells[0], id);
    face.normal = {normal.x() / face.surface, normal.y() / face.surface};
    face.toLeft = between(cellCenters[face.left], faceCenters[id]);
    face.toRight = between(cellCenters[face.right], faceCenters[id]);
    return face;
  };
  for (FaceId id : topology.faces())
    if (!topology.isBoundaryFace(id))
      innerFaces.push_back(makeFace(id));
  const auto &toFace = topology.getBoundFaceToFace();
  for (BoundFaceId id = 0; id < toFace.size(); id++)
    boundaryFaces.push_back({makeFace(toFace[id]), boundaries[id]});

  // Gradient of the linear function that is the closest to the values of the
  // neighbours (least squares). It is exact for a linear function, whatever the
  // shape of the cells is.
  neighbours.resize(amountCells);
  for (const Face &face : innerFaces) {
    neighbours[face.left].push_back({face.right, {}});
    neighbours[face.right].push_back({face.left, {}});
  }
  for (size_t cell = 0; cell < amountCells; cell++) {
    double xx = 0, xy = 0, yy = 0;
    auto offsetTo = [&](const Neighbour &neighbour) {
      return between(cellCenters[CellId(cell)],
                     cellCenters[CellId(neighbour.cell)]);
    };
    for (const Neighbour &neighbour : neighbours[cell]) {
      const Vector2 offset = offsetTo(neighbour);
      const double weight = 1 / dot(offset, offset);
      xx += weight * offset[0] * offset[0];
      xy += weight * offset[0] * offset[1];
      yy += weight * offset[1] * offset[1];
    }
    const double determinant = xx * yy - xy * xy;
    // Neighbours in a single direction: the state stays constant in the cell
    const bool isDefined = determinant > 1e-10 * (xx + yy) * (xx + yy);
    for (Neighbour &neighbour : neighbours[cell]) {
      const Vector2 offset = offsetTo(neighbour);
      const double scale =
          isDefined ? 1 / (determinant * dot(offset, offset)) : 0;
      neighbour.weight = {scale * (yy * offset[0] - xy * offset[1]),
                          scale * (xx * offset[1] - xy * offset[0])};
    }
  }

  current.assign(amountCells, incoming);
  gradients.resize(amountCells);
  isShocked.resize(amountCells);
  isFragile.resize(amountCells);
  balances.resize(amountCells);
  timeSteps.resize(amountCells);
}

void EulerSolver::computeGradients() {
  const auto reference =
      toArray({incomingState.density,
               {incomingState.soundSpeed(), incomingState.soundSpeed()},
               incomingState.pressure});
  for (size_t cell = 0; cell < current.size(); cell++) {
    const auto values = toArray(current[cell]);
    Gradient gradient = {};
    auto lowest = values, highest = values;
    for (const Neighbour &neighbour : neighbours[cell]) {
      const auto others = toArray(current[neighbour.cell]);
      for (size_t v = 0; v < 4; v++) {
        const double difference = others[v] - values[v];
        gradient[v][0] += neighbour.weight[0] * difference;
        gradient[v][1] += neighbour.weight[1] * difference;
        lowest[v] = std::min(lowest[v], others[v]);
        highest[v] = std::max(highest[v], others[v]);
      }
    }
    isShocked[cell] = highest[3] > STRONG_RATIO * lowest[3];
    if (isFragile[cell]) {
      gradients[cell] = {};
      continue;
    }
    // Limiter of Venkatakrishnan: reduce the gradient when it would create
    // values out of the range of the neighbours, which makes the shocks
    // oscillate. The variations that are negligible at the scale of the cell
    // are ignored, otherwise the limiter never settles and the flow does not
    // converge.
    const double size = 5 * std::sqrt(volumes[cell]);
    for (size_t v = 0; v < 4; v++) {
      const double negligible =
          size * size * size * reference[v] * reference[v];
      double limiter = 1;
      for (const Vector2 &offset : toFaces[cell]) {
        const double change = dot(gradient[v], offset);
        if (std::abs(change) < 1e-14 * reference[v])
          continue;
        const double allowed =
            (change > 0 ? highest[v] : lowest[v]) - values[v];
        const double squared = allowed * allowed + negligible;
        limiter = std::min(
            limiter, (squared + 2 * change * allowed) /
                         (squared + 2 * change * change + change * allowed));
      }
      gradient[v][0] *= limiter;
      gradient[v][1] *= limiter;
    }
    gradients[cell] = gradient;
  }
}

GasState EulerSolver::reconstruct(size_t cell, const Vector2 &offset) const {
  const Gradient &gradient = gradients[cell];
  GasState res = current[cell];
  res.density += dot(gradient[0], offset);
  res.velocity[0] += dot(gradient[1], offset);
  res.velocity[1] += dot(gradient[2], offset);
  res.pressure += dot(gradient[3], offset);
  return res.isPhysical() ? res : current[cell];
}

// Pressure of the gas against a wall, that stops its normal velocity. It is the
// one between the gas and its own reflection. Using the pressure inside of the
// cell instead is only correct when the gas already slides along the wall: when
// it is faster than the sound, it would go through without being stopped.
static double wallPressure(const GasState &inside, const Vector2 &normal) {
  const double normalVelocity = dot(inside.velocity, normal);
  GasState reflection = inside;
  for (size_t d = 0; d < 2; d++)
    reflection.velocity[d] -= 2 * normalVelocity * normal[d];
  const Conserved flux = hllcFlux(inside, reflection, normal);
  return flux[1] * normal[0] + flux[2] * normal[1];
}

Conserved EulerSolver::boundaryFlux(const BoundaryFace &face) const {
  const GasState inside = reconstruct(face.left, face.toLeft);
  switch (face.type) {
  case EulerBoundary::Wall: {
    // Nothing goes through, only the pressure remains
    const double pressure = wallPressure(inside, face.normal);
    return {0, pressure * face.normal[0], pressure * face.normal[1], 0};
  }
  case EulerBoundary::Inlet:
    return hllcFlux(inside, incomingState, face.normal);
  case EulerBoundary::Outlet: {
    const double normalVelocity = dot(inside.velocity, face.normal);
    // Faster than the sound, nothing can come back from outside
    if (normalVelocity >= inside.soundSpeed())
      return eulerFlux(inside, face.normal);
    // The pressure is imposed. The entropy and the outgoing wave come from the
    // inside.
    GasState outside = inside;
    outside.pressure = incomingState.pressure;
    outside.density = inside.density *
                      std::pow(outside.pressure / inside.pressure, 1 / GAMMA);
    const double change =
        2 / (GAMMA - 1) * (inside.soundSpeed() - outside.soundSpeed());
    outside.velocity[0] += change * face.normal[0];
    outside.velocity[1] += change * face.normal[1];
    return eulerFlux(outside, face.normal);
  }
  }
  throw std::logic_error("Unknown boundary condition");
}

void EulerSolver::computeBalances() {
  computeGradients();
  std::fill(balances.begin(), balances.end(), Conserved{});
  for (const Face &face : innerFaces) {
    const GasState left = reconstruct(face.left, face.toLeft);
    const GasState right = reconstruct(face.right, face.toRight);
    const Conserved flux = isShocked[face.left] || isShocked[face.right]
                               ? hllFlux(left, right, face.normal)
                               : hllcFlux(left, right, face.normal);
    for (size_t i = 0; i < flux.size(); i++) {
      balances[face.left][i] -= flux[i] * face.surface;
      balances[face.right][i] += flux[i] * face.surface;
    }
  }
  for (const BoundaryFace &face : boundaryFaces) {
    const Conserved flux = boundaryFlux(face);
    for (size_t i = 0; i < flux.size(); i++)
      balances[face.left][i] -= flux[i] * face.surface;
  }
}

double EulerSolver::computeTimeSteps(bool isLocal, double cfl) {
  // Speed at which the information leaves each cell, through all its faces
  std::fill(timeSteps.begin(), timeSteps.end(), 0);
  auto add = [&](size_t cell, const Face &face) {
    const GasState &state = current[cell];
    timeSteps[cell] +=
        face.surface / 2 *
        (std::abs(dot(state.velocity, face.normal)) + state.soundSpeed());
  };
  for (const Face &face : innerFaces) {
    add(face.left, face);
    add(face.right, face);
  }
  for (const BoundaryFace &face : boundaryFaces)
    add(face.left, face);
  if (isLocal) {
    for (double &timeStep : timeSteps)
      timeStep = cfl / timeStep;
    return 0;
  }
  double duration = std::numeric_limits<double>::max();
  for (size_t cell = 0; cell < volumes.size(); cell++)
    duration = std::min(duration, cfl * volumes[cell] / timeSteps[cell]);
  return duration;
}

bool EulerSolver::store(const std::vector<GasState> &states) {
  bool res = true;
  for (size_t cell = 0; cell < states.size(); cell++)
    if (!states[cell].isPhysical()) {
      res = false;
      isFragile[cell] = true;
      for (const Neighbour &neighbour : neighbours[cell])
        isFragile[neighbour.cell] = true;
    }
  if (res)
    current = states;
  return res;
}

EulerSolver::Step EulerSolver::step(bool isLocal, double maxDuration) {
  const std::vector<GasState> previous = current;
  std::vector<GasState> next(current.size());
  std::fill(isFragile.begin(), isFragile.end(), false);

  double cfl = CFL;
  for (size_t attempt = 0; attempt < MAX_ATTEMPTS; attempt++) {
    // First only lower the precision around the cells that fail, then the time
    // step as well
    if (attempt > 1)
      cfl /= 2;
    current = previous;
    const double duration =
        std::min(computeTimeSteps(isLocal, cfl), maxDuration);
    if (!isLocal)
      for (size_t cell = 0; cell < volumes.size(); cell++)
        timeSteps[cell] = duration / volumes[cell];

    // Runge-Kutta of order 2 (Heun): average of the beginning and of 2 steps
    auto advanceCell = [&](size_t cell) {
      Conserved res = current[cell].toConserved();
      for (size_t i = 0; i < res.size(); i++)
        res[i] += timeSteps[cell] * balances[cell][i];
      return res;
    };
    computeBalances();
    for (size_t cell = 0; cell < next.size(); cell++)
      next[cell] = GasState::fromConserved(advanceCell(cell));
    if (!store(next))
      continue;
    computeBalances();
    double change = 0;
    for (size_t cell = 0; cell < next.size(); cell++) {
      const Conserved before = previous[cell].toConserved();
      Conserved after = advanceCell(cell);
      for (size_t i = 0; i < after.size(); i++)
        after[i] = (before[i] + after[i]) / 2;
      next[cell] = GasState::fromConserved(after);
      change += (after[0] - before[0]) * (after[0] - before[0]);
    }
    if (store(next))
      return {std::sqrt(change / next.size()) / incomingState.density,
              duration};
  }
  current = previous;
  throw std::runtime_error(
      "Euler solver: the computation diverged, the density "
      "or the pressure becomes negative");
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

double EulerSolver::boundaryPressure(BoundFaceId id) const {
  const BoundaryFace &face = boundaryFaces.at(id);
  const GasState inside = reconstruct(face.left, face.toLeft);
  return face.type == EulerBoundary::Wall ? wallPressure(inside, face.normal)
                                          : inside.pressure;
}

template <typename Function>
CellArray<double> EulerSolver::makeArray(size_t rows,
                                         Function &&function) const {
  CellArray<double> res(current.size(), rows);
  for (size_t cell = 0; cell < current.size(); cell++)
    for (size_t row = 0; row < rows; row++)
      res(cell, row) = function(current[cell], row);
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
