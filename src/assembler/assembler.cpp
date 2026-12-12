#include "assembler.hpp"
#include "assembler/assembler_context.hpp"
#include "assembler/iterator_manager.hpp"
#include "assembler/stack_manager.hpp"
#include "equation/index.hpp"
#include "equation/location.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include <cmath>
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
  case combine(LocationFace, LocationBoundFace):
    topo.buildBoundFaceIds();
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
        indices[data.createSlot] = data.location;
        if (!data.isAcrossFace)
          handleBuild(topo, indices[data.sourceSlot], data.location);
      }
    }
  }
}

// Position of the instruction that ends the sum beginning at the given one
static size_t findSumEnd(const AssemblerContext &context, size_t sumBegin) {
  const auto slot = context.rpnNodes(sumBegin).data.dataSumBegin.createSlot;
  size_t position = sumBegin + 1;
  // Nested sums have a different slot
  while (context.rpnNodes(position).type != RPNTypeSumEnd ||
         context.rpnNodes(position).data.dataSumEnd.createSlot != slot)
    position++;
  return position;
}

size_t Assembler::amountItem(Topology &topo, Location loc) {
  switch (loc) {
  case LocationNode:
    return topo.numNodes();
  case LocationFace:
    return topo.numFaces();
  case LocationCell:
    return topo.numCells();
  case LocationBoundFace:
    return topo.numBoundaryFaces();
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
      if (node.type == RPNTypeSumBegin && !itManager.beginSum(node)) {
        instructionPointer = findSumEnd(context, instructionPointer);
        continue;
      }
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
    return mesh.faceSurfaces()[FaceId{value}];
  case LocationCell:
    return mesh.cellVolumes()[CellId{value}];
  case LocationBoundFace:
    return mesh.faceSurfaces()[mesh.topology.getBoundFaceToFace()[value]];
  };
  assert(false && "Should not reach this point");
  return 0;
}

static double normalOf(Mesh &mesh, IteratorManager &itManager,
                       const RPNDataNormal &data) {
  const CellId cell{itManager.getIndex(data.cellSlot)};
  const IndexValue other = itManager.getIndex(data.otherSlot);
  const size_t component = data.component;
  switch (itManager.getIndexLocation(data.otherSlot)) {
  case LocationNode:
    return mesh.nodeNormal(cell, NodeId{other})[component];
  case LocationFace:
    return mesh.faceNormal(cell, FaceId{other})[component];
  case LocationCell:
  case LocationBoundFace:
    break;
  };
  assert(false && "A normal is only defined on a face or a node");
  return 0;
}

static double positionOf(Mesh &mesh, Location loc, IndexValue value,
                         size_t component) {
  switch (loc) {
  case LocationNode:
    return mesh.geometry[NodeId{value}](component);
  case LocationFace:
    return mesh.faceBarycenters()[FaceId{value}][component];
  case LocationCell:
    return mesh.cellBarycenters()[CellId{value}][component];
  case LocationBoundFace:
    return mesh.faceBarycenters()[mesh.topology.getBoundFaceToFace()[value]]
                                 [component];
  };
  assert(false && "Should not reach this point");
  return 0;
}

RPNStats Assembler::computeStats() {
  RPNStats stats = RPNStats::init();
  for (RPN &rpn : rpns)
    stats.merge(computeRPNStats(rpn));
  return stats;
}

AssemblerContext Assembler::createContext(Mesh &mesh) {
  // CHECK: the indices of the equation were made for a given dimension
  checkEquation(mesh.dimension() == dimension,
                "it is written in dimension " + std::to_string(dimension) +
                    " but the mesh is in dimension " +
                    std::to_string(mesh.dimension()));
  const RPNStats stats = computeStats();
  const RPN rpn = linearize(rpns);

  // CHECK: a field made on another mesh has nothing to do with this one
  for (const RPNField &field : rpn.fields)
    checkEquation(field.values.extent(0) ==
                      amountItem(mesh.topology, field.location),
                  "a field on " + toString(field.location) +
                      " does not have the size of the mesh");

  precomputeRequiredMeshConnectivity(mesh, stats.maxSimultaneousIndices);

  const size_t amountRootItems = amountItem(mesh.topology, rootLocation);
  Kokkos::View<RPNNode *> nodes(rpn.nodes.size());
  for (size_t i = 0; i < rpn.nodes.size(); i++)
    nodes(i) = rpn.nodes[i];
  return {
      .mesh = mesh,
      .amountRootNodeItems = amountRootItems,
      .rootLocation = rootLocation,
      .rpnNodes = nodes,
      .fields = rpn.fields,
      .iterators = Kokkos::View<AssemblerIterator **>(
          amountRootItems, stats.maxSimultaneousIndices),
      .stacks = Kokkos::View<double **>(amountRootItems, stats.maxDepth),
  };
}

/*
 * Run the RPN on a given root item. `contribute(row, value, unknown)` is called
 * for each term that is added to a row of the item. The unknown is the one that
 * is multiplied by the value, or invalidElement if there is none.
 */
template <typename Contribute>
static void runOnItem(AssemblerContext &context, size_t rootId,
                      size_t unknownSize, Contribute &&contribute) {
  Mesh &mesh = context.mesh;
  size_t currentRow = 0;

  StackManager stack(Kokkos::subview(context.stacks, rootId, Kokkos::ALL));
  IteratorManager itManager(context, rootId, context.rootLocation);

  IndexValue unknown = invalidElement;
  for (size_t instructionPointer = 0;
       instructionPointer < context.rpnNodes.size(); instructionPointer++) {
    auto node = context.rpnNodes(instructionPointer);
    switch (node.type) {
    case RPNTypeSumBegin:
      if (!itManager.beginSum(node))
        instructionPointer = findSumEnd(context, instructionPointer);
      break;

    case RPNTypeSumEnd:
      if (itManager.endSum(node) == RestartLoop)
        instructionPointer -= node.data.dataSumEnd.amountChildren;
      [[fallthrough]];

    case RPNTypeContribute: {
      if (!stack.empty()) {
        double value = stack.pop();
        contribute(currentRow, value, unknown);
        unknown = invalidElement;
      }
      break;
    }

    case RPNTypeUnknown:
      unknown =
          itManager.getIndex(node.data.dataUnknown.indexSlot) * unknownSize +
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
      stack.push(volumeOf(mesh, itManager.getIndexLocation(node.data.indexSlot),
                          itManager.getIndex(node.data.indexSlot)));
      break;
    case RPNTypeMeshNormal:
      stack.push(normalOf(mesh, itManager, node.data.dataNormal));
      break;
    case RPNTypeMeshDistance: {
      auto &data = node.data.dataDistance;
      stack.push(
          mesh.distanceAcross(CellId{itManager.getIndex(data.cellSlot)},
                              FaceId{itManager.getIndex(data.faceSlot)}));
      break;
    }
    case RPNTypeMeshPosition: {
      auto &data = node.data.dataPosition;
      stack.push(positionOf(mesh, itManager.getIndexLocation(data.indexSlot),
                            itManager.getIndex(data.indexSlot),
                            data.component));
      break;
    }
    case RPNTypeField: {
      auto &data = node.data.dataField;
      stack.push(context.fields[data.fieldId].values(
          itManager.getIndex(data.indexSlot), data.row));
      break;
    }
    case RPNTypeInverse:
      stack.push(1 / stack.pop());
      break;
    case RPNTypeSin:
      stack.push(std::sin(stack.pop()));
      break;
    case RPNTypeCos:
      stack.push(std::cos(stack.pop()));
      break;
    case RPNTypeInvalid:
      assert(false && "Those RPN are not handled");
      break;
    }
  }
}

LinearSystemMatrix Assembler::assemble(Mesh &mesh) {
  // CHECK: without unknown there is no system, only values
  checkEquation(hasUnknown,
                "it has no unknown, it must be computed and not assembled");
  for (RPN &rpn : rpns)
    std::cout << rpn << std::endl;
  std::cout << computeStats() << std::endl;

  AssemblerContext context = createContext(mesh);

  auto [amountCoeffInSystem, coeffOffsets] = computeAmountCoeff(context);
  std::cout << "FOUND " << amountCoeffInSystem << " COEFFS " << std::endl;

  LinearSystemMatrix mat(amountCoeffInSystem,
                         context.amountRootNodeItems * unknownSize);
  for (size_t rootId = 0; rootId < context.amountRootNodeItems; rootId++) {
    size_t coeffOffset = coeffOffsets(rootId);
    runOnItem(context, rootId, unknownSize,
              [&](size_t row, double value, IndexValue unknown) {
                const size_t systemRow = rootId * unknownSize + row;
                if (unknown != invalidElement)
                  mat.setUnknown(coeffOffset++, value, systemRow, unknown);
                else
                  mat.addKnown(systemRow, -value);
              });
  }
  return mat;
}

void Assembler::computeInto(Mesh &mesh, Kokkos::View<double **> values) {
  // CHECK: the value of an unknown is not available before solving the system
  checkEquation(!hasUnknown,
                "it has an unknown, it must be assembled and not computed");
  AssemblerContext context = createContext(mesh);
  for (size_t rootId = 0; rootId < context.amountRootNodeItems; rootId++)
    runOnItem(context, rootId, unknownSize,
              [&](size_t row, double value, IndexValue) {
                values(rootId, row) += value;
              });
}
