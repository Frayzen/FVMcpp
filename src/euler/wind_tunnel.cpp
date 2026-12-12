#include "wind_tunnel.hpp"
#include <algorithm>
#include <stdexcept>

// The side of the tunnel on which the face is
enum class Side { Left, Right, FloorOrCeiling, Airfoil };

static Side sideOf(Mesh &mesh, BoundFaceId id,
                   const AirfoilTunnelOptions &options) {
  const FaceId face = mesh.topology.getBoundFaceToFace()[id];
  const Coord center = mesh.faceBarycenters()[face];
  const double tolerance = 1e-9 * (options.upper[0] - options.lower[0]);
  auto isOn = [&](double value, double limit) {
    return std::abs(value - limit) < tolerance;
  };
  if (isOn(center.x(), options.lower[0]))
    return Side::Left;
  if (isOn(center.x(), options.upper[0]))
    return Side::Right;
  if (isOn(center.y(), options.lower[1]) || isOn(center.y(), options.upper[1]))
    return Side::FloorOrCeiling;
  return Side::Airfoil;
}

static BoundFaceValue<EulerBoundary>
makeBoundaries(Mesh &mesh, const AirfoilTunnelOptions &options) {
  BoundFaceValue<EulerBoundary> res(mesh.topology.numBoundaryFaces());
  for (BoundFaceId id = 0; id < res.size(); id++)
    switch (sideOf(mesh, id, options)) {
    case Side::Left:
      res[id] = EulerBoundary::Inlet;
      break;
    case Side::Right:
      res[id] = EulerBoundary::Outlet;
      break;
    case Side::FloorOrCeiling:
    case Side::Airfoil:
      res[id] = EulerBoundary::Wall;
      break;
    }
  return res;
}

static GasState incomingAir(double mach) {
  if (!(mach > 0))
    throw std::invalid_argument("Wind tunnel: the air must come from the left, "
                                "with a positive Mach number");
  // The speed of the sound sqrt(gamma p / density) is 1
  return {.density = 1, .velocity = {mach, 0}, .pressure = 1 / GAMMA};
}

WindTunnel::WindTunnel(const Contour &airfoil, const WindTunnelOptions &options)
    : mesh(createAirfoilTunnel(airfoil, options.mesh)),
      solver(mesh, makeBoundaries(mesh, options.mesh),
             incomingAir(options.mach)) {
  auto [left, right] = std::minmax_element(airfoil.begin(), airfoil.end());
  chord = (*right)[0] - (*left)[0];
  for (BoundFaceId id = 0; id < mesh.topology.numBoundaryFaces(); id++)
    if (sideOf(mesh, id, options.mesh) == Side::Airfoil)
      airfoilFaces.push_back(id);
}

double WindTunnel::toCoefficient(double pressure) const {
  const GasState &air = solver.incoming();
  return (pressure - air.pressure) /
         (air.density * dot(air.velocity, air.velocity) / 2);
}

WindTunnel::Forces WindTunnel::forces() {
  Forces res = {0, 0};
  const BoundFaceValue<double> pressures = solver.boundaryPressures();
  for (BoundFaceId id : airfoilFaces) {
    const FaceId face = mesh.topology.getBoundFaceToFace()[id];
    // Goes out of the air, so towards the airfoil
    const Coord normal =
        mesh.faceNormal(mesh.topology.getFaceCells(face)[0], face);
    const double coefficient = toCoefficient(pressures[id]);
    res.drag += coefficient * normal.x() / chord;
    res.lift += coefficient * normal.y() / chord;
  }
  return res;
}

CellArray<double> WindTunnel::pressureCoefficient() const {
  CellArray<double> res = solver.pressure();
  for (size_t cell = 0; cell < res.size(); cell++)
    res(cell, 0) = toCoefficient(res(cell, 0));
  return res;
}

double WindTunnel::stagnationCoefficient() const {
  const BoundFaceValue<double> pressures = solver.boundaryPressures();
  double highest = 0;
  for (BoundFaceId id : airfoilFaces)
    highest = std::max(highest, pressures[id]);
  return toCoefficient(highest);
}
