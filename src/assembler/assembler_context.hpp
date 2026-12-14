#pragma once

#include "assembler/index.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <Kokkos_Core.hpp>
#include "mesh/mesh.hpp"

struct AssemblerIterator {
  Location location;
  IndexValue *list;
  uint8_t currentValuePosition;
  uint8_t amountValues;
  IndexValue currentValue;
};

struct AssemblerContext {
  Mesh &mesh;
  size_t amountRootNodeItems;
  Location rootLocation;
  Kokkos::View<RPNNode *> rpnNodes;
  Kokkos::View<AssemblerIterator **> iterators;
};
