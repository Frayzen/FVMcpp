#pragma once

#include "assembler/assembler_context.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "mesh/device_mesh.hpp"

enum EndSumBehavior {
  RestartLoop,
  ExitLoop,
};

/*
 * The items that the indices currently stand for, while running the
 * instructions on a root item. It only exists inside of the kernels, so
 * everything is in the header: a GPU cannot call a function that is compiled in
 * another file.
 */
class IteratorManager {
  const DeviceMesh &mesh;
  DeviceView<AssemblerIterator *> iterators;

  struct List {
    const IndexValue *values;
    size_t size;
  };

  template <typename Id>
  KOKKOS_FUNCTION static List listOf(const DeviceLists<Id> &lists,
                                     size_t item) {
    const size_t begin = lists.begin(item);
    return {asValues(lists.data.data() + begin), lists.end(item) - begin};
  }

  // An id only contains its value
  template <typename Id>
  KOKKOS_FUNCTION static const IndexValue *asValues(const Id *ids) {
    static_assert(sizeof(Id) == sizeof(IndexValue));
    return reinterpret_cast<const IndexValue *>(ids);
  }

  KOKKOS_FUNCTION List getList(const AssemblerIterator &from,
                               Location to) const {
    const size_t item = from.currentValue;
    switch (combine(from.location, to)) {
    case combine(LocationCell, LocationNode):
      return listOf(mesh.cellNodes, item);
    case combine(LocationCell, LocationFace):
      return listOf(mesh.cellFaces, item);
    case combine(LocationCell, LocationCell):
      return listOf(mesh.cellNeighbours, item);
    case combine(LocationFace, LocationBoundFace):
      return {asValues(&mesh.faceToBoundary(item, 0)),
              mesh.isBoundary(item) ? size_t(1) : size_t(0)};
    default:
      // Already rejected by the assembler before starting the kernel
      Kokkos::abort("Unhandled combination of locations");
      return {nullptr, 0};
    }
  }

public:
  KOKKOS_FUNCTION IteratorManager(const AssemblerContext &context,
                                  size_t rootId)
      : mesh(context.mesh),
        iterators(Kokkos::subview(context.iterators, rootId, Kokkos::ALL)) {
    const size_t ROOT_INDEX_ID = 0;
    AssemblerIterator &rootIterator = iterators(ROOT_INDEX_ID);
    rootIterator.list = nullptr;
    rootIterator.currentValuePosition = 0;
    rootIterator.amountValues = 1;
    rootIterator.currentValue = static_cast<IndexValue>(rootId);
    rootIterator.location = context.rootLocation;
  }

  KOKKOS_FUNCTION IndexValue getIndex(size_t indexId) const {
    return iterators(indexId).currentValue;
  }
  KOKKOS_FUNCTION Location getIndexLocation(size_t indexId) const {
    return iterators(indexId).location;
  }

  // Returns false if there is nothing to sum, the body must then be skipped
  KOKKOS_FUNCTION bool beginSum(const RPNNode &node) const {
    KOKKOS_ASSERT(node.type == RPNTypeSumBegin);
    const RPNDataSumBegin &data = node.data.dataSumBegin;
    const AssemblerIterator &from = iterators(data.sourceSlot);
    List list;
    if (data.isAcrossFace) {
      const size_t face = iterators(data.faceSlot).currentValue;
      const CellId &opposite =
          mesh.faceCells(face, mesh.oppositeSide(from.currentValue, face));
      list = {asValues(&opposite),
              opposite == EmptyItem ? size_t(0) : size_t(1)};
    } else
      list = getList(from, data.location);

    AssemblerIterator &created = iterators(data.createSlot);
    created.location = data.location;
    created.amountValues = static_cast<uint32_t>(list.size);
    created.currentValuePosition = 0;
    created.list = list.values;
    if (list.size == 0)
      return false;
    created.currentValue = list.values[0];
    return true;
  }

  KOKKOS_FUNCTION EndSumBehavior endSum(const RPNNode &node) const {
    KOKKOS_ASSERT(node.type == RPNTypeSumEnd);
    AssemblerIterator &it = iterators(node.data.dataSumEnd.createSlot);
    it.currentValuePosition++;
    if (it.currentValuePosition == it.amountValues)
      return ExitLoop;
    it.currentValue = it.list[it.currentValuePosition];
    return RestartLoop;
  }
};
