#include "iterator_manager.hpp"
#include "kmock/view.hpp"

static Kokkos::pair<IndexValue *, size_t> getList(Topology &topo,
                                                  IndexValue referenceIndex,
                                                  Location referenceLocation,
                                                  Location location) {
  switch (combine(referenceLocation, location)) {
  case combine(LocationCell, LocationNode): {
    auto nodes = topo.getCellNodes(CellId{referenceIndex});
    return {(IndexValue *)nodes.view.data(), nodes.size};
  }
  case combine(LocationCell, LocationFace): {
    auto faces = topo.getCellFaces(CellId{referenceIndex});
    return {(IndexValue *)faces.view.data(), faces.size};
  }
  case combine(LocationCell, LocationCell): {
    auto neighbours = topo.getCellNeighbour(CellId{referenceIndex});
    return {(IndexValue *)neighbours.view.data(), neighbours.size};
  }
  case combine(LocationFace, LocationBoundFace): {
    auto boundFace = topo.getFaceBoundFace(FaceId{referenceIndex});
    return {(IndexValue *)boundFace.view.data(), boundFace.size};
  }
  default:
    std::cerr << "Combination " << referenceLocation << " x " << location
              << std::endl;
    assert(false && "Unhandle combination");
    break;
  }
  return {nullptr, 0};
}

bool IteratorManager::beginSum(RPNNode &node) {
  assert(node.type == RPNTypeSumBegin);
  RPNDataSumBegin &data = node.data.dataSumBegin;
  AssemblerIterator &createIterator = iterators(data.createSlot);
  const AssemblerIterator &fromIterator = iterators(data.sourceSlot);
  Kokkos::pair<IndexValue *, size_t> res;
  if (data.isAcrossFace) {
    auto opposite =
        topo.getOppositeCell(CellId{fromIterator.currentValue},
                             FaceId{iterators(data.faceSlot).currentValue});
    res = {(IndexValue *)opposite.view.data(), opposite.size};
  } else
    res = getList(topo, fromIterator.currentValue, fromIterator.location,
                  data.location);
  createIterator.location = data.location;
  createIterator.amountValues = res.second;
  createIterator.currentValuePosition = 0;
  createIterator.list = res.first;
  if (res.second == 0)
    return false;
  createIterator.currentValue = res.first[0];
  return true;
}

EndSumBehavior IteratorManager::endSum(RPNNode &node) {
  assert(node.type == RPNTypeSumEnd);
  auto &it = iterators(node.data.dataSumEnd.createSlot);
  it.currentValuePosition++;
  if (it.currentValuePosition == it.amountValues)
    return ExitLoop;
  it.currentValue = it.list[it.currentValuePosition];
  return RestartLoop;
}

IndexValue IteratorManager::getIndex(size_t indexId) {
  return iterators(indexId).currentValue;
}

Location IteratorManager::getIndexLocation(size_t indexId) {
  return iterators(indexId).location;
}

size_t IteratorManager::getAmountValuesIndex(size_t indexId) {
  return iterators(indexId).amountValues;
}
