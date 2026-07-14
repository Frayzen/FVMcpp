#pragma once

#include "mesh/dimension.hpp"
#include "mesh/item_id.hpp"
#include <cassert>
#include <cmath>
#include <iostream>
#include <ostream>
#include <vector>

class Coord {
  friend class Geometry;
  friend std::ostream &operator<<(std::ostream &os, const Coord &coord);

private:
  Dimension dimension;
  const double *data;
  Coord(const double *data, Dimension dimension)
      : dimension(dimension), data(data) {}

public:
  double x() const { return data[0]; }
  double y() const {
    assert(dimension > Dimension::one);
    return data[1];
  }
  double z() const {
    assert(dimension > Dimension::two);
    return data[2];
  }

  double distance(const Coord &other) const {
    assert(other.dimension == dimension);
    double r = 0;
    for (int i = 0; i < dimension; i++) {
      auto v = (data[i] - other.data[i]);
      r += v * v;
    }
    return std::sqrt(r);
  }
};

inline std::ostream &operator<<(std::ostream &os, const Coord &coord) {
  os << "[";
  for (int d = 0; d < coord.dimension; d++) {
    os << coord.data[d];
    if (d != coord.dimension)
      os << ", ";
  }
  os << "]";
  return os;
}

class Geometry {
public:
  const Dimension dimension;

  std::vector<std::vector<double>> nodes;

  Geometry(Dimension dimension) : dimension(dimension) {};

  void addNode(std::vector<double> node) {
    assert(node.size() == static_cast<size_t>(dimension));
    nodes.push_back(node);
  };

  Coord operator[](NodeId nodeId) const {
    auto &vec = nodes[nodeId];
    return Coord(vec.data(), toDimension(vec.size()));
  }
};
