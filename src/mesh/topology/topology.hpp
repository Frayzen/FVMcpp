#pragma once
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include "mesh/mesh_items/per_item_value.hpp"
#include "mesh/mesh_items/per_item_vector.hpp"
#include <cassert>
#include <iostream>
#include <memory>
#include <ranges>

class Topology {
private:
  FaceArray<CellId> face_to_cells;

  std::shared_ptr<FaceValue<BoundFaceId>> face_to_bound_face;
  std::shared_ptr<BoundFaceValue<FaceId>> bound_face_to_face;
  void _buildBoundFaceIds();

public:
  CellVector<FaceId> cell_to_faces;
  FaceVector<NodeId> face_to_nodes;

  std::shared_ptr<CellVector<NodeId>> cell_to_nodes;

  const int nbNodes;

  Topology(int nbNodes) : nbNodes(nbNodes) {}

  size_t numCells() const { return cell_to_faces.size(); }
  auto cells() const { return std::views::iota(CellId{0}, numCells()); }
  size_t numFaces() const { return face_to_nodes.size(); }
  auto faces() const { return std::views::iota(FaceId{0}, numFaces()); }
  size_t numNodes() const { return nbNodes; }
  auto nodes() const { return std::views::iota(NodeId{0}, numNodes()); }
  template <ItemType itemType> constexpr size_t numItems() {
    switch (itemType) {
    case ItemType::cell:
      return numCells();
    case ItemType::face:
      return numFaces();
    case ItemType::node:
      return numNodes();
    default:
      static_assert(false && "Unknown item");
      return 0;
    }
  }

  ItemValues<FaceId> getCellFaces(CellId cellId);
  OrderedItemValues<NodeId> getFaceNodes(CellId cellId, FaceId faceId);
  ItemValues<NodeId> getUnorderedFaceNodes(FaceId faceId) const;
  ItemValues<ItemIdT<ItemType::node>> getCellNodes(CellId cellId);
  ItemValues<CellId> getFaceCells(FaceId faceId) const;
  CellId getCellNeighbour(CellId cellId, size_t i);

  bool isBoundaryFace(FaceId faceId) const;
  const FaceValue<BoundFaceId> &getFaceToBoundFace();
  const BoundFaceValue<FaceId> &getBoundFaceToFace();
  size_t numBoundaryFaces();

  friend class TopologyBuilder;
};

template <std::ranges::input_range R>
std::ostream &printRange(std::ostream &os, const R &r) {
  os << '[';
  bool first = true;
  for (const auto &x : r) {
    if (!first)
      os << ", ";
    first = false;
    os << x;
  }
  return os << ']';
}

std::ostream &operator<<(std::ostream &os, Topology &topo);
