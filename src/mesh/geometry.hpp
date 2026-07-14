#pragma once

#include "mesh/coord.hpp"
#include "mesh/dimension.hpp"
#include "mesh/item_id.hpp"
#include <cassert>
#include <vector>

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
