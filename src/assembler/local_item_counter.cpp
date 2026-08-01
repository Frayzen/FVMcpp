#include "local_item_counter.hpp"

Coord LocalItemCounter::getItemCoords(FVMLocation location, size_t itemId) {
  // Always assume cell centered for now
  // TODO: change to not cell centered
  assert(mainItemLocation == FVMLocation::CellCenter);
  switch (location) {
  case FVMLocation::CellCenter:
    assert(itemId < 1);
    return mesh.cellBarycenters()[mainItemId];
  case FVMLocation::FaceCenter: {
    auto faces = mesh.topology.getCellFaces(mainItemId);
    assert(itemId < faces.size);
    return mesh.faceBarycenters()[faces[itemId]];
  }
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in getItemCoord(): " << location
              << "\n";
    assert(false && "Unsupported operation in handleSpaceVar()");
    return Coord(3);
  }
  std::cerr << "Unsupported operation in getItemCoord(): " << location << "\n";
  assert(false && "Unsupported operation in handleSpaceVar()");
  return Coord(3);
}

size_t LocalItemCounter::itemAmount(FVMLocation location) {
  switch (location) {
  case FVMLocation::CellCenter:
    assert(_cellCount != -1 && "Cell count not precomputed");
    return _cellCount;
  case FVMLocation::FaceCenter:
    assert(_faceCount != -1 && "Face count not precomputed");
    return _faceCount;
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in itemAmount(): " << location << "\n";
    assert(false && "Unsupported operation in itemAmount()");
  }
  return 0;
}

size_t LocalItemCounter::coeffAmount(FVMLocation location) {
  switch (location) {
  case FVMLocation::CellCenter:
    assert(_cellCount != -1 && "Cell count not precomputed");
    return _cellCount + 1;
  case FVMLocation::FaceCenter:
    assert(_faceCount != -1 && "Face count not precomputed");
    return _faceCount + 2;
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in coeffAmount(): " << location << "\n";
    assert(false && "Unsupported operation in coeffAmount()");
  }
  return 0;
}

void LocalItemCounter::precomputeCellCount() {
  assert(_cellCount == -1);
  switch (mainItemLocation) {
  case FVMLocation::CellCenter:
    _cellCount = 1;
    break;
  case FVMLocation::FaceCenter:
    _cellCount = mesh.topology.getCellFaces(mainItemId).size;
    break;
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in precomputeCellCount(): "
              << mainItemLocation << "\n";
    assert(false && "Unsupported operation in precomputeCellCount()");
  }
}

void LocalItemCounter::precomputeFaceCount() {
  assert(_faceCount == -1);
  switch (mainItemLocation) {
  case FVMLocation::CellCenter:
    _faceCount = mesh.topology.getCellFaces(mainItemId).size;
    break;
  case FVMLocation::FaceCenter:
    _faceCount = 1;
    break;
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in precomputeFaceCount(): "
              << mainItemLocation << "\n";
    assert(false && "Unsupported operation in precomputeFaceCount()");
  }
}

void LocalItemCounter::precomputeNodeCount() {
  assert(_nodeCount == -1);
  switch (mainItemLocation) {
  case FVMLocation::CellCenter:
    _nodeCount = mesh.topology.getCellNodes(mainItemId).size;
    break;
  case FVMLocation::FaceCenter:
    _nodeCount = mesh.topology.getUnorderedFaceNodes(mainItemId).size;
    break;
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in precomputeNodeCount(): "
              << mainItemLocation << "\n";
    assert(false && "Unsupported operation in precomputeNodeCount()");
  }
}

void LocalItemCounter::precompute(bool countCells, bool countFaces,
                                  bool countNodes) {
  assert(!built && "LocalItemCounter already built");
  if (_cellCount == -1 && countCells)
    precomputeCellCount();
  if (_faceCount == -1 && countFaces)
    precomputeFaceCount();
  if (_nodeCount == -1 && countNodes)
    precomputeNodeCount();
  built = true;
}

bool LocalItemCounter::isBuilt() { return built; }

std::tuple<bool, bool, bool>
getItemCountFlags(std::vector<RPNNode> &rpn_pipeline) {
  bool cellUsed = false;
  bool faceUsed = false;
  bool nodeUsed = false;
  for (const auto &node : rpn_pipeline) {
    switch (node.location) {
    case FVMLocation::CellCenter:
      cellUsed = true;
      break;
    case FVMLocation::FaceCenter:
      faceUsed = true;
      break;
    case FVMLocation::Unknown:
      std::cerr << "Unsupported operation in getItemCountFlags(): "
                << node.location << "\n";
      assert(false && "Unsupported operation in getItemCountFlags()");
    }
  }
  return {cellUsed, faceUsed, nodeUsed};
}
