#pragma once

#include "mesh/coord.hpp"
#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "utils/memory.hpp"
#include <cassert>

class Geometry {
public:
  const Dimension dimension;

  HostView<double **> nodes;

  Geometry(const size_t nbNode, Dimension dimension)
      : dimension(dimension),
        nodes("nodes", nbNode, static_cast<size_t>(dimension)) {};

  HostView<double *> operator[](NodeId nodeId) const {
    return Kokkos::subview(nodes, static_cast<size_t>(nodeId), Kokkos::ALL());
  }

  const double &operator()(NodeId nodeId, Dimension dim) const {
    return nodes(static_cast<size_t>(nodeId), static_cast<size_t>(dim));
  }
  double &operator()(NodeId nodeId, Dimension dim) {
    return nodes(static_cast<size_t>(nodeId), static_cast<size_t>(dim));
  }
};
