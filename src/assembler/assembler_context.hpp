#pragma once

#include "equation/index.hpp"
#include "equation/rpn/rpn.hpp"
#include "kmock/view.hpp"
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
  std::vector<RPNField> fields;
  Kokkos::View<AssemblerIterator **> iterators;
  Kokkos::View<double **> stacks;
};
