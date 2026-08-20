#pragma once

#include "assembler/assembler_context.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "mesh/topology/topology.hpp"
class IteratorManager {
  Topology &topo;
  Kokkos::View<AssemblerIterator *> iterators;

public:
  IteratorManager(AssemblerContext &context, Index currentId,
                  Location rootLocation)
      : topo(context.mesh.topology),
        iterators(Kokkos::subview(context.iterators, currentId, Kokkos::ALL)) {
    const size_t ROOT_INDEX_ID = 0;
    auto &rootIterator = iterators(ROOT_INDEX_ID);
    rootIterator.list = nullptr;
    rootIterator.amountValues = 1;
    rootIterator.currentValue = currentId;
    rootIterator.location = rootLocation;
  }

  Index getIndex(size_t indexId);
  Location getIndexLocation(size_t indexId);
  size_t getAmountValuesIndex(size_t indexId);
  void pushIterator(RPNNode &node);
  bool loopOver(RPNNode &node);
};
