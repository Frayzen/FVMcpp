#include "mesh/airfoil_tunnel.hpp"
#include "mesh/topology/topology_builder.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>

using Point = std::array<double, 2>;

static void check(bool condition, const std::string &message) {
  if (!condition)
    throw std::invalid_argument("Cannot mesh the airfoil: " + message);
}

static double cross(const Point &a, const Point &b) {
  return a[0] * b[1] - a[1] * b[0];
}

static double signedArea(const Contour &contour) {
  double res = 0;
  for (size_t i = 0; i < contour.size(); i++)
    res += cross(contour[i], contour[(i + 1) % contour.size()]) / 2;
  return res;
}

// Counterclockwise, from the rightmost point and without repeated point
static Contour normalize(Contour contour) {
  auto same = [](const Point &a, const Point &b) {
    return std::hypot(a[0] - b[0], a[1] - b[1]) < 1e-12;
  };
  contour.erase(std::unique(contour.begin(), contour.end(), same),
                contour.end());
  while (contour.size() > 1 && same(contour.front(), contour.back()))
    contour.pop_back();
  check(contour.size() >= 3, "the contour needs at least 3 points");
  if (signedArea(contour) < 0)
    std::reverse(contour.begin(), contour.end());
  std::rotate(contour.begin(), std::max_element(contour.begin(), contour.end()),
              contour.end());
  return contour;
}

// Angle of each point on the circle from which a flat plate with the same chord
// is obtained: x = cos(angle), from 0 to 2 pi along the contour
static std::vector<double> computeAngles(const Contour &contour, double left,
                                         double right) {
  std::vector<double> res;
  bool isUpper = true;
  for (const Point &point : contour) {
    const double x = (2 * point[0] - left - right) / (right - left);
    const double angle = std::acos(std::clamp(x, -1., 1.));
    res.push_back(isUpper ? angle : 2 * std::numbers::pi - angle);
    if (point[0] == left)
      isUpper = false;
  }
  for (size_t i = 1; i < res.size(); i++)
    check(res[i] > res[i - 1], "both sides of the contour must go from its "
                               "leftmost point to its rightmost one");
  return res;
}

// Where the line from the center with the given angle meets the tunnel
static Point projectOnTunnel(const Point &center, double angle,
                             const AirfoilTunnelOptions &options) {
  const Point direction = {std::cos(angle), std::sin(angle)};
  double distance = std::numeric_limits<double>::max();
  size_t side = 0;
  for (size_t d = 0; d < 2; d++) {
    if (std::abs(direction[d]) < 1e-12)
      continue;
    const double limit = direction[d] > 0 ? options.upper[d] : options.lower[d];
    const double current = (limit - center[d]) / direction[d];
    if (current < distance) {
      distance = current;
      side = d;
    }
  }
  Point res = {center[0] + distance * direction[0],
               center[1] + distance * direction[1]};
  // Exactly on the side
  res[side] = direction[side] > 0 ? options.upper[side] : options.lower[side];
  return res;
}

// The nearest point of each corner is moved on it, otherwise it would be cut
static void snapCorners(Contour &outer, const AirfoilTunnelOptions &options) {
  for (double x : {options.lower[0], options.upper[0]})
    for (double y : {options.lower[1], options.upper[1]}) {
      auto nearest = std::min_element(outer.begin(), outer.end(),
                                      [&](const Point &a, const Point &b) {
                                        return std::hypot(a[0] - x, a[1] - y) <
                                               std::hypot(b[0] - x, b[1] - y);
                                      });
      *nearest = {x, y};
    }
}

Mesh createAirfoilTunnel(Contour contour, const AirfoilTunnelOptions &options) {
  check(options.layers > 0 && options.stride > 0,
        "the layers and the stride must be positive");
  contour = normalize(contour);
  // The leftmost point is kept too, so that the chord does not change
  const size_t leftmost =
      std::min_element(contour.begin(), contour.end()) - contour.begin();
  Contour airfoil;
  for (size_t i = 0; i < contour.size(); i++)
    if (i == leftmost ||
        (i < leftmost ? i : i - leftmost) % options.stride == 0)
      airfoil.push_back(contour[i]);

  const double right = contour[0][0], left = contour[leftmost][0];
  const double halfChord = (right - left) / 2;
  const Point center = {(left + right) / 2,
                        (contour[0][1] + contour[leftmost][1]) / 2};
  const double cosAttack = std::cos(options.angleOfAttack);
  const double sinAttack = std::sin(options.angleOfAttack);
  // From the axes of the airfoil to the ones of the tunnel
  auto toTunnel = [&](double x, double y) -> Point {
    return {center[0] + x * cosAttack + y * sinAttack,
            center[1] - x * sinAttack + y * cosAttack};
  };

  const std::vector<double> angles = computeAngles(airfoil, left, right);
  const size_t around = airfoil.size();
  Contour outer;
  for (double angle : angles)
    outer.push_back(
        projectOnTunnel(center, angle - options.angleOfAttack, options));
  snapCorners(outer, options);

  // The last ellipse is about as high as the tunnel
  const double height = options.upper[1] - options.lower[1];
  check(height > 2 * halfChord, "the tunnel must be higher than the chord");
  const double maxRadius = std::acosh(height / (2 * halfChord));
  auto ellipse = [&](double radius, double angle) {
    return toTunnel(halfChord * std::cosh(radius) * std::cos(angle),
                    halfChord * std::sinh(radius) * std::sin(angle));
  };

  const size_t amountNodes = around * (options.layers + 1);
  Geometry geometry(amountNodes, Dimension::two);
  auto nodeAt = [&](size_t i, size_t layer) {
    return static_cast<NodeId>(layer * around + i % around);
  };
  for (size_t i = 0; i < around; i++) {
    const Point inner =
        toTunnel(airfoil[i][0] - center[0], airfoil[i][1] - center[1]);
    const Point first = ellipse(0, angles[i]);
    const Point last = ellipse(maxRadius, angles[i]);
    for (size_t layer = 0; layer <= options.layers; layer++) {
      const double t = static_cast<double>(layer) / options.layers;
      const Point base = ellipse(t * maxRadius, angles[i]);
      // Each correction vanishes on the opposite side. The outer one is cubic
      // to leave the cells around the airfoil almost unchanged.
      for (int d = 0; d < 2; d++)
        geometry(nodeAt(i, layer), d) = base[d] +
                                        (1 - t) * (inner[d] - first[d]) +
                                        t * t * t * (outer[i][d] - last[d]);
    }
  }

  TopologyBuilder builder(amountNodes);
  std::map<std::pair<NodeId, NodeId>, FaceId> faces;
  auto getOrCreateFace = [&](NodeId a, NodeId b) {
    auto [it, isNew] = faces.try_emplace(
        std::minmax(a, b), static_cast<FaceId>(builder.numFaces()));
    if (isNew)
      builder.face_to_nodes.appendRow({a, b});
    return it->second;
  };
  for (size_t layer = 0; layer < options.layers; layer++)
    for (size_t i = 0; i < around; i++) {
      // Counterclockwise, as the cells of createCartesianGrid
      const std::array<NodeId, 4> nodes = {
          nodeAt(i, layer), nodeAt(i, layer + 1), nodeAt(i + 1, layer + 1),
          nodeAt(i + 1, layer)};
      std::vector<FaceId> cellFaces;
      for (size_t n = 0; n < 4; n++) {
        const NodeId previous = nodes[(n + 3) % 4], current = nodes[n],
                     next = nodes[(n + 1) % 4];
        const Point before = {geometry(current, 0) - geometry(previous, 0),
                              geometry(current, 1) - geometry(previous, 1)};
        const Point after = {geometry(next, 0) - geometry(current, 0),
                             geometry(next, 1) - geometry(current, 1)};
        check(cross(before, after) > 0,
              "some cells are folded, the airfoil may be too close to the "
              "tunnel or its shape too irregular");
        cellFaces.push_back(getOrCreateFace(current, next));
      }
      builder.cell_to_faces.appendRow(cellFaces);
    }
  return Mesh(geometry, builder.build());
}
