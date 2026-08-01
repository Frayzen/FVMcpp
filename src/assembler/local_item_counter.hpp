#pragma once

#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "pde/rpn_node.hpp"

class LocalItemCounter {
  using ItemId = CellId::base_type;

private:
  Mesh &mesh;

  ssize_t _cellCount;
  ssize_t _faceCount;
  ssize_t _nodeCount;

  FVMLocation mainItemLocation;
  ItemId mainItemId;

  bool built = false;

  void precomputeCellCount();
  void precomputeFaceCount();
  void precomputeNodeCount();

public:
  LocalItemCounter(Mesh &mesh, FVMLocation location, ItemId itemId)
      : mesh(mesh), _cellCount(-1), _faceCount(-1), _nodeCount(-1),
        mainItemLocation(location), mainItemId(itemId) {}

  bool isBuilt();
  void precompute(bool countCells, bool countFaces, bool countNodes);

  size_t coeffAmount(FVMLocation location);
  size_t itemAmount(FVMLocation location);

  Coord getItemCoords(FVMLocation location, size_t itemId);
};

std::tuple<bool, bool, bool>
getItemCountFlags(std::vector<RPNNode> &rpn_pipeline);
