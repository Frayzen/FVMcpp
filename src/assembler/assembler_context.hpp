#pragma once

#include "equation/rpn/rpn_node.hpp"
#include "kmock/view.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"

using Index = NodeId::base_type;

struct AssemblerIterator {
  Location location;
  Index *list;
  uint8_t currentValuePosition;
  uint8_t amountValues;
  Index currentValue;
};

struct AssemblerContext {
  Mesh &mesh;
  size_t amountRootNodeItems;
  Location rootLocation;
  Kokkos::View<RPNNode *> nodes;
  Kokkos::View<AssemblerIterator **> iterators;
};
