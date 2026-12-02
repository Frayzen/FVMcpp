#include "assembler.hpp"
#include "assembler/assembler_context.hpp"
#include "assembler/iterator_manager.hpp"
#include "equation/location.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "matrix/linsys_mat.hpp"
#include <map>
#include <set>

static void handleBuild(Topology &topo, Location from, Location to) {
  switch (combine(from, to)) {
  case combine(LocationCell, LocationFace):
    // std::cout << "Building CELL to FACE" << std::endl;
    break;
  case combine(LocationCell, LocationCell):
    // std::cout << "Building CELL to CELL" << std::endl;
    topo.buildCellNeighbours();
    break;
  case combine(LocationCell, LocationNode):
    // std::cout << "Building CELL to NODE" << std::endl;
    topo.buildCellToNodes();
    break;
  case combine(LocationFace, LocationNode):
    // std::cout << "Building FACE to NODE" << std::endl;
    break;

  default:
    std::cerr << "Values " << from << " and " << to
              << " are not yet implemented ";
    throw std::runtime_error(" Unhandled values ");
    break;
  }
}

void Assembler::precomputeRequiredMeshConnectivity(Mesh &m, size_t maxIndices) {
  auto &topo = m.topology;
  std::vector<Location> indices(maxIndices);
  indices[0] = rootLocation;
  for (auto rpn : rpns) {
    std::map<size_t, size_t> oldToNewId;
    for (auto node : rpn.nodes) {
      if (node.type == RPNTypeSumBegin) {
        RPNDataSumBegin data = node.data.dataSumBegin;
        indices[data.createIndex] = data.location;
        handleBuild(topo, indices[data.sourceIndexRef], data.location);
      }
    }
  }
}

size_t amountItem(Topology &topo, Location loc) {
  switch (loc) {
  case LocationNode:
    return topo.numNodes();
  case LocationFace:
    return topo.numFaces();
  case LocationCell:
    return topo.numCells();
  }
  return 0;
}

size_t computeAmountCoeff(AssemblerContext &context) {
  size_t amountReduced = 0;
  const size_t MAX_ENCOUNTERED_INDICES = 16;
  for (size_t rootId = 0; rootId < context.amountRootNodeItems; rootId++) {
    IteratorManager itManager(context, rootId, context.rootLocation);

    IndexValue encounteredIds[MAX_ENCOUNTERED_INDICES] = {};
    Location encounteredLocs[MAX_ENCOUNTERED_INDICES] = {};
    size_t amountEncountered = 0;

    for (size_t instructionPointer = 0;
         instructionPointer < context.rpnNodes.size(); instructionPointer++) {
      auto node = context.rpnNodes(instructionPointer);
      if (node.type == RPNTypeSumBegin)
        itManager.beginSum(node);
      if (node.type == RPNTypeSumEnd) {
        if (itManager.endSum(node) == RestartLoop)
          instructionPointer -= node.data.dataSumEnd.amountChildren;
      }
      if (node.type == RPNTypeUnknown) {
        auto curIndex = itManager.getIndex(node.data.dataUnknown.indexRef);
        auto curLocation =
            itManager.getIndexLocation(node.data.dataUnknown.indexRef);
        bool foundInEncountered = false;
        for (size_t i = 0; i < amountEncountered; i++) {
          if (encounteredIds[i] == curIndex &&
              encounteredLocs[i] == curLocation)
            foundInEncountered = true;
        }
        if (!foundInEncountered) {
          encounteredIds[amountEncountered] = curIndex;
          encounteredLocs[amountEncountered] = curLocation;
          amountEncountered++;
        }
      }
    }
    amountReduced += amountEncountered;
  }
  return amountReduced;
}

void Assembler::assemble(Mesh &mesh) {
  size_t amountRootIndexItem = amountItem(mesh.topology, rootLocation);

  RPNStats stats = RPNStats::init();
  for (RPN rpn : rpns) {
    RPNStats cur = computeRPNStats(rpn);
    std::cout << rpn << std::endl;
    stats.merge(cur);
  }
  std::cout << stats << std::endl;

  AssemblerContext context = {
      .mesh = mesh,
      .amountRootNodeItems = amountRootIndexItem,
      .rootLocation = rootLocation,
      .rpnNodes = linearize(rpns),
      .iterators = Kokkos::View<AssemblerIterator **>(
          amountRootIndexItem, stats.maxSimultaneousIndices),
  };

  precomputeRequiredMeshConnectivity(mesh, stats.maxSimultaneousIndices);

  size_t amountCoeffInSystem = computeAmountCoeff(context);
  std::cout << "FOUND " << amountCoeffInSystem << " COEFFS " << std::endl;

  Kokkos::View<double **> stackView(amountRootIndexItem, stats.maxDepth);

  // size_t nbKnowns = amountRootIndexItem;
  // std::map<IndexRef, Location> indexToLocation;
  // for (RPN &rpn : rpns) {
  //   for (RPNNode &node : rpn.nodes) {
  //     if (node.type == RPNTypeUnknown) {
  //       RPNDataUnknown &data = node.data.dataUnknown;
  //       if (indexToLocation.contains(data.indexRef))
  //         continue;
  //       indexToLocation.insert(data.indexRef) data.indexRef;
  //       Location lcoation nbKnowns += amountItem(mesh.topology, location);
  //     }
  //   }
  // }

  // LinearSystemMatrix mat(amountCoeffInSystem, nbKnowns);

  for (size_t rootId = 0; rootId < amountRootIndexItem; rootId++) {
    auto stack = Kokkos::subview(stackView, rootId, Kokkos::ALL);
  }
}
