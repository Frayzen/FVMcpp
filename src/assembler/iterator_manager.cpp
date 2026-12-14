#include "iterator_manager.hpp"
#include <Kokkos_Core.hpp>

static Kokkos::pair<IndexValue *, size_t> getList(Topology &topo,
                                                  IndexValue referenceIndex,
                                                  Location referenceLocation,
                                                  Location location) {
  switch (combine(referenceLocation, location)) {
  case combine(LocationCell, LocationNode): {
    auto nodes = topo.getCellNodes(referenceIndex);
    return {(IndexValue *)nodes.view.data(), nodes.size};
  }
  case combine(LocationCell, LocationFace): {
    auto faces = topo.getCellFaces(referenceIndex);
    return {(IndexValue *)faces.view.data(), faces.size};
  }
  case combine(LocationCell, LocationCell): {
    auto neighbours = topo.getCellNeighbour(referenceIndex);
    return {(IndexValue *)neighbours.view.data(), neighbours.size};
  }
  default:
    std::cerr << "Combination " << referenceLocation << " x " << location
              << std::endl;
    assert(false && "Unhandle combination");
    break;
  }
  return {nullptr, 0};
}

void IteratorManager::beginSum(RPNNode &node) {
  assert(node.type == RPNTypeSumBegin);
  RPNDataSumBegin &data = node.data.dataSumBegin;
  AssemblerIterator &createIterator = iterators(data.createIndex);
  const AssemblerIterator &fromIterator = iterators(data.sourceIndexRef);
  auto res = getList(topo, fromIterator.currentValue, fromIterator.location,
                     data.location);
  createIterator.location = data.location;
  createIterator.amountValues = res.second;
  createIterator.currentValuePosition = 0;
  createIterator.list = res.first;
  createIterator.currentValue = res.first[0];
}

EndSumBehavior IteratorManager::endSum(RPNNode &node) {
  assert(node.type == RPNTypeSumEnd);
  auto &it = iterators(node.data.dataSumEnd.createIndex);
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
