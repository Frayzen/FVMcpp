#include "assembler.hpp"
#include "assembler/assembler_context.hpp"
#include "assembler/index.hpp"
#include "assembler/iterator_manager.hpp"
#include "assembler/stack_manager.hpp"
#include "equation/location.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include <map>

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

std::pair<size_t, Kokkos::View<size_t *>>
computeAmountCoeff(AssemblerContext &context) {
  size_t amountReduced = 0;
  Kokkos::View<size_t *> coeffOffsets(context.amountRootNodeItems);
  for (size_t rootId = 0; rootId < context.amountRootNodeItems; rootId++) {
    IteratorManager itManager(context, rootId, context.rootLocation);

    // The assembly writes one coefficient per unknown encountered (duplicated
    // (row, col) pairs are summed when the matrix is consumed), so this count
    // must match it exactly or the root items would overwrite each other.
    size_t amountCoeffs = 0;

    for (size_t instructionPointer = 0;
         instructionPointer < context.rpnNodes.size(); instructionPointer++) {
      auto node = context.rpnNodes(instructionPointer);
      if (node.type == RPNTypeSumBegin)
        itManager.beginSum(node);
      if (node.type == RPNTypeSumEnd) {
        if (itManager.endSum(node) == RestartLoop)
          instructionPointer -= node.data.dataSumEnd.amountChildren;
      }
      if (node.type == RPNTypeUnknown)
        amountCoeffs++;
    }
    // WARNING: this is the reduce part and cannot be parallelized in a
    // straightforward way
    coeffOffsets(rootId) = amountReduced;
    amountReduced += amountCoeffs;
  }
  return {amountReduced, coeffOffsets};
}

static double volumeOf(Mesh &mesh, Location loc, IndexValue value) {
  switch (loc) {
  case LocationNode:
    return 1;
  case LocationFace:
    return mesh.faceSurfaces()[value];
  case LocationCell:
    return mesh.cellVolumes()[value];
  };
  assert(false && "Should not reach this point");
  return 0;
}

LinearSystemMatrix Assembler::assemble(Mesh &mesh) {
  assert(mesh.dimension() == dimension);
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

  auto [amountCoeffInSystem, coeffOffsets] = computeAmountCoeff(context);
  std::cout << "FOUND " << amountCoeffInSystem << " COEFFS " << std::endl;

  Kokkos::View<double **> stackView(amountRootIndexItem, stats.maxDepth);

  size_t nbKnowns = amountRootIndexItem * unknownSize;
  LinearSystemMatrix mat(amountCoeffInSystem, nbKnowns);

  for (size_t i = 0; i < context.rpnNodes.size(); i++) {
    std::cout << "NODE [" << i << "] :" << context.rpnNodes(i).type
              << std::endl;
  }

  for (size_t rootId = 0; rootId < amountRootIndexItem; rootId++) {
    size_t coeffOffset = coeffOffsets(rootId);
    size_t currentRow = rootId * unknownSize;

    StackManager stack(Kokkos::subview(stackView, rootId, Kokkos::ALL));
    IteratorManager itManager(context, rootId, context.rootLocation);

    IndexValue unknown = invalidElement;
    for (size_t instructionPointer = 0;
         instructionPointer < context.rpnNodes.size(); instructionPointer++) {
      auto node = context.rpnNodes(instructionPointer);
      switch (node.type) {
      case RPNTypeSumBegin:
        itManager.beginSum(node);
        break;

      case RPNTypeSumEnd:
        if (itManager.endSum(node) == RestartLoop)
          instructionPointer -= node.data.dataSumEnd.amountChildren;
        [[fallthrough]];

      case RPNTypeContribute: {
        if (!stack.empty()) {
          double value = stack.pop();
          if (unknown != invalidElement)
            mat.setUnknown(coeffOffset++, value, currentRow, unknown);
          else
            mat.setKnown(currentRow, -value);
          unknown = invalidElement;
        }
        break;
      }

      case RPNTypeUnknown:
        unknown =
            itManager.getIndex(node.data.dataUnknown.indexRef) * unknownSize +
            node.data.dataUnknown.unknownRow;
        stack.push(1);
        break;

      case RPNTypeScalar:
        stack.push(node.data.scalar);
        break;

      case RPNTypePlus:
        stack.push(stack.pop() + stack.pop());
        break;

      case RPNTypeMul:
        stack.push(stack.pop() * stack.pop());
        break;

      case RPNTypeNewRow:
        assert(stack.empty());
        currentRow++;
        break;
      case RPNTypeMeshVolume:
        stack.push(volumeOf(mesh,
                            itManager.getIndexLocation(node.data.indexRef),
                            itManager.getIndex(node.data.indexRef)));
        break;
      case RPNTypeInvalid:
      case RPNTypeSin:
      case RPNTypeCos:
        assert(false && "Those RPN are not handled");
        break;
      }
    }
  }
  return mat;
}
