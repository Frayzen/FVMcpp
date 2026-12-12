#include "assembler.hpp"
#include "assembler/assembler_context.hpp"
#include "assembler/iterator_manager.hpp"
#include "assembler/stack_manager.hpp"
#include "equation/index.hpp"
#include "equation/location.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include <iostream>
#include <stdexcept>

// What has to be computed to go from an item to the ones that are connected to
// it
static unsigned partsOfSum(Location from, Location to) {
  switch (combine(from, to)) {
  case combine(LocationCell, LocationFace):
  case combine(LocationFace, LocationNode):
    return 0;
  case combine(LocationCell, LocationCell):
    return MeshCellNeighbours;
  case combine(LocationCell, LocationNode):
    return MeshCellNodes;
  case combine(LocationFace, LocationBoundFace):
    return MeshBoundaryFaces;
  default:
    std::cerr << "Values " << from << " and " << to
              << " are not yet implemented ";
    throw std::runtime_error(" Unhandled values ");
  }
}

static unsigned partsOfVolume(Location location) {
  switch (location) {
  case LocationNode:
    return 0;
  case LocationFace:
    return MeshFaceSurfaces;
  case LocationCell:
    return MeshCellVolumes;
  case LocationBoundFace:
    return MeshFaceSurfaces | MeshBoundaryFaces;
  }
  return 0;
}

static unsigned partsOfPosition(Location location) {
  switch (location) {
  case LocationNode:
    return 0;
  case LocationFace:
    return MeshFaceBarycenters;
  case LocationCell:
    return MeshCellBarycenters;
  case LocationBoundFace:
    return MeshFaceBarycenters | MeshBoundaryFaces;
  }
  return 0;
}

unsigned Assembler::requiredMeshParts(size_t maxIndices) const {
  unsigned res = 0;
  std::vector<Location> indices(maxIndices);
  indices[0] = rootLocation;
  for (const RPN &rpn : rpns)
    for (const RPNNode &node : rpn.nodes)
      switch (node.type) {
      case RPNTypeSumBegin: {
        const RPNDataSumBegin &data = node.data.dataSumBegin;
        indices[data.createSlot] = data.location;
        if (!data.isAcrossFace)
          res |= partsOfSum(indices[data.sourceSlot], data.location);
        break;
      }
      case RPNTypeMeshVolume:
        res |= partsOfVolume(indices[node.data.indexSlot]);
        break;
      case RPNTypeMeshPosition:
        res |= partsOfPosition(indices[node.data.dataPosition.indexSlot]);
        break;
      case RPNTypeMeshNormal:
        res |= MeshFaceNormals;
        break;
      case RPNTypeMeshDistance:
        res |= MeshCellBarycenters | MeshFaceBarycenters;
        break;
      default:
        break;
      }
  return res;
}

// Position of the instruction that ends the sum beginning at the given one
static KOKKOS_FUNCTION size_t findSumEnd(const AssemblerContext &context,
                                         size_t sumBegin) {
  const IndexSlot slot =
      context.rpnNodes(sumBegin).data.dataSumBegin.createSlot;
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

/*
 * The assembly writes one coefficient per unknown encountered (duplicated
 * (row, col) pairs are summed when the matrix is consumed), so this count must
 * match it exactly or the root items would overwrite each other.
 */
static KOKKOS_FUNCTION size_t countCoeffs(const AssemblerContext &context,
                                          size_t rootId) {
  const IteratorManager itManager(context, rootId);
  size_t res = 0;
  for (size_t instructionPointer = 0;
       instructionPointer < context.rpnNodes.extent(0); instructionPointer++) {
    const RPNNode &node = context.rpnNodes(instructionPointer);
    if (node.type == RPNTypeSumBegin && !itManager.beginSum(node))
      instructionPointer = findSumEnd(context, instructionPointer);
    else if (node.type == RPNTypeSumEnd &&
             itManager.endSum(node) == RestartLoop)
      instructionPointer -= node.data.dataSumEnd.amountChildren;
    else if (node.type == RPNTypeUnknown)
      res++;
  }
  return res;
}

// Position of the first coefficient of each root item, returns the total amount
static size_t computeCoeffOffsets(const AssemblerContext &context,
                                  const DeviceView<size_t *> &offsets) {
  DeviceView<size_t *> amounts("amountCoeffs", context.amountRootNodeItems);
  Kokkos::parallel_for(
      "Assembler::countCoeffs", context.amountRootNodeItems,
      KOKKOS_LAMBDA(const size_t rootId) {
        amounts(rootId) = countCoeffs(context, rootId);
      });
  size_t total = 0;
  Kokkos::parallel_scan(
      "Assembler::coeffOffsets", context.amountRootNodeItems,
      KOKKOS_LAMBDA(const size_t rootId, size_t &sum, const bool isFinal) {
        if (isFinal)
          offsets(rootId) = sum;
        sum += amounts(rootId);
      },
      total);
  return total;
}

static KOKKOS_FUNCTION double volumeOf(const DeviceMesh &mesh, Location loc,
                                       IndexValue value) {
  switch (loc) {
  case LocationNode:
    return 1;
  case LocationFace:
    return mesh.faceSurfaces(value, 0);
  case LocationCell:
    return mesh.cellVolumes(value, 0);
  case LocationBoundFace:
    return mesh.faceSurfaces(mesh.faceOfBoundary(value), 0);
  };
  Kokkos::abort("Should not reach this point");
  return 0;
}

static KOKKOS_FUNCTION double normalOf(const DeviceMesh &mesh,
                                       const IteratorManager &itManager,
                                       const RPNDataNormal &data) {
  const IndexValue cell = itManager.getIndex(data.cellSlot);
  const IndexValue other = itManager.getIndex(data.otherSlot);
  switch (itManager.getIndexLocation(data.otherSlot)) {
  case LocationNode:
    return mesh.nodeNormal(cell, other, data.component);
  case LocationFace:
    return mesh.faceNormal(cell, other, data.component);
  case LocationCell:
  case LocationBoundFace:
    break;
  };
  Kokkos::abort("A normal is only defined on a face or a node");
  return 0;
}

static KOKKOS_FUNCTION double positionOf(const DeviceMesh &mesh, Location loc,
                                         IndexValue value, size_t component) {
  switch (loc) {
  case LocationNode:
    return mesh.nodes(value, component);
  case LocationFace:
    return mesh.faceBarycenters(value, component);
  case LocationCell:
    return mesh.cellBarycenters(value, component);
  case LocationBoundFace:
    return mesh.faceBarycenters(mesh.faceOfBoundary(value), component);
  };
  Kokkos::abort("Should not reach this point");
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

  HostView<RPNNode *> nodes("rpnNodes", rpn.nodes.size());
  for (size_t i = 0; i < rpn.nodes.size(); i++)
    nodes(i) = rpn.nodes[i];

  size_t amountValues = 0;
  for (const RPNField &field : rpn.fields)
    amountValues += field.values.size();
  HostView<double *> values("fieldValues", amountValues);
  HostView<FieldRange *> ranges("fieldRanges", rpn.fields.size());
  size_t offset = 0;
  for (size_t i = 0; i < rpn.fields.size(); i++) {
    const HostView<double **> &field = rpn.fields[i].values;
    ranges(i) = {offset, field.extent(1)};
    for (size_t item = 0; item < field.extent(0); item++)
      for (size_t row = 0; row < field.extent(1); row++)
        values(offset++) = field(item, row);
  }

  const size_t amountRootItems = amountItem(mesh.topology, rootLocation);
  return {
      .mesh = mesh.onDevice(requiredMeshParts(stats.maxSimultaneousIndices)),
      .amountRootNodeItems = amountRootItems,
      .rootLocation = rootLocation,
      .unknownSize = unknownSize,
      .rpnNodes = toDevice(nodes),
      .fieldValues = toDevice(values),
      .fieldRanges = toDevice(ranges),
      .iterators = DeviceView<AssemblerIterator **>(
          "iterators", amountRootItems, stats.maxSimultaneousIndices),
      .stacks =
          DeviceView<double **>("stacks", amountRootItems, stats.maxDepth),
  };
}

/*
 * Run the RPN on a given root item. `contribute(row, value, unknown)` is called
 * for each term that is added to a row of the item. The unknown is the one that
 * is multiplied by the value, or invalidElement if there is none.
 *
 * Several items run at the same time: it must only write what belongs to its
 * own root item.
 */
template <typename Contribute>
static KOKKOS_FUNCTION void runOnItem(const AssemblerContext &context,
                                      size_t rootId, Contribute contribute) {
  const DeviceMesh &mesh = context.mesh;
  size_t currentRow = 0;

  StackManager stack(Kokkos::subview(context.stacks, rootId, Kokkos::ALL));
  const IteratorManager itManager(context, rootId);

  IndexValue unknown = invalidElement;
  for (size_t instructionPointer = 0;
       instructionPointer < context.rpnNodes.extent(0); instructionPointer++) {
    const RPNNode &node = context.rpnNodes(instructionPointer);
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
      unknown = static_cast<IndexValue>(
          itManager.getIndex(node.data.dataUnknown.indexSlot) *
              context.unknownSize +
          node.data.dataUnknown.unknownRow);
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
      KOKKOS_ASSERT(stack.empty());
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
      const auto &data = node.data.dataDistance;
      stack.push(mesh.distanceAcross(itManager.getIndex(data.cellSlot),
                                     itManager.getIndex(data.faceSlot)));
      break;
    }
    case RPNTypeMeshPosition: {
      const auto &data = node.data.dataPosition;
      stack.push(positionOf(mesh, itManager.getIndexLocation(data.indexSlot),
                            itManager.getIndex(data.indexSlot),
                            data.component));
      break;
    }
    case RPNTypeField: {
      const auto &data = node.data.dataField;
      const FieldRange &range = context.fieldRanges(data.fieldId);
      stack.push(context.fieldValues(
          range.offset + itManager.getIndex(data.indexSlot) * range.rows +
          data.row));
      break;
    }
    case RPNTypeInverse:
      stack.push(1 / stack.pop());
      break;
    case RPNTypeSin:
      stack.push(Kokkos::sin(stack.pop()));
      break;
    case RPNTypeCos:
      stack.push(Kokkos::cos(stack.pop()));
      break;
    case RPNTypeInvalid:
      Kokkos::abort("Those RPN are not handled");
      break;
    }
  }
}

// Store the terms of a root item in the linear system
struct ContributeToSystem {
  DeviceView<double *> knowns, coeffs;
  DeviceView<uint32_t *> rows, cols;
  size_t firstRow;
  size_t position; // of the next coefficient

  KOKKOS_FUNCTION void operator()(size_t row, double value,
                                  IndexValue unknown) {
    const size_t systemRow = firstRow + row;
    if (unknown == invalidElement) {
      // On the other side of the equation. A row can have several known terms.
      knowns(systemRow) += -value;
      return;
    }
    coeffs(position) = value;
    rows(position) = static_cast<uint32_t>(systemRow);
    cols(position) = unknown;
    position++;
  }
};

// Add the terms of a root item to its values
struct ContributeToValues {
  DeviceView<double **> values;
  size_t rootId;

  KOKKOS_FUNCTION void operator()(size_t row, double value, IndexValue) const {
    values(rootId, row) += value;
  }
};

LinearSystemMatrix Assembler::assemble(Mesh &mesh) {
  // CHECK: without unknown there is no system, only values
  checkEquation(hasUnknown,
                "it has no unknown, it must be computed and not assembled");
  for (RPN &rpn : rpns)
    std::cout << rpn << std::endl;
  std::cout << computeStats() << std::endl;

  const AssemblerContext context = createContext(mesh);
  const size_t amountItems = context.amountRootNodeItems;

  DeviceView<size_t *> coeffOffsets("coeffOffsets", amountItems);
  const size_t amountCoeffs = computeCoeffOffsets(context, coeffOffsets);
  std::cout << "FOUND " << amountCoeffs << " COEFFS " << std::endl;

  // The views are zero initialized
  const DeviceView<double *> knowns("knowns", amountItems * unknownSize);
  const DeviceView<double *> coeffs("coeffs", amountCoeffs);
  const DeviceView<uint32_t *> rows("rows", amountCoeffs);
  const DeviceView<uint32_t *> cols("cols", amountCoeffs);
  Kokkos::parallel_for(
      "Assembler::assemble", amountItems, KOKKOS_LAMBDA(const size_t rootId) {
        runOnItem(context, rootId,
                  ContributeToSystem{knowns, coeffs, rows, cols,
                                     rootId * context.unknownSize,
                                     coeffOffsets(rootId)});
      });
  return LinearSystemMatrix(toHost(knowns), toHost(coeffs), toHost(rows),
                            toHost(cols));
}

static DeviceView<double **> computeValues(const AssemblerContext &context) {
  DeviceView<double **> res("values", context.amountRootNodeItems,
                            context.unknownSize);
  Kokkos::parallel_for(
      "Assembler::compute", context.amountRootNodeItems,
      KOKKOS_LAMBDA(const size_t rootId) {
        runOnItem(context, rootId, ContributeToValues{res, rootId});
      });
  return res;
}

void Assembler::computeInto(Mesh &mesh, HostView<double **> values) {
  // CHECK: the value of an unknown is not available before solving the system
  checkEquation(!hasUnknown,
                "it has an unknown, it must be assembled and not computed");
  Kokkos::deep_copy(values, toHost(computeValues(createContext(mesh))));
}
