#pragma once

#include "assembler/assembler_context.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "mesh/topology/topology.hpp"

enum EndSumBehavior {
  RestartLoop,
  ExitLoop,
};

class IteratorManager {
  Topology &topo;
  Kokkos::View<AssemblerIterator *> iterators;

public:
  IteratorManager(AssemblerContext &context, IndexValue currentId,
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

  IndexValue getIndex(size_t indexId);
  Location getIndexLocation(size_t indexId);
  size_t getAmountValuesIndex(size_t indexId);
  // Returns false if there is nothing to sum, the body must then be skipped
  bool beginSum(RPNNode &node);
  EndSumBehavior endSum(RPNNode &node);
};
