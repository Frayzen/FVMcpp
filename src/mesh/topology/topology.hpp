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

public:
  // NECESSARY BUILD
  CellVector<FaceId> cell_to_faces;
  FaceVector<NodeId> face_to_nodes;

  // OPTIONAL BUILD
  CellVector<NodeId> cell_to_nodes;
  CellVector<CellId> cell_neighbours;

  const int nbNodes;

  Topology(int nbNodes) : nbNodes(nbNodes) {}

  size_t numCells() const { return cell_to_faces.size(); }
  auto cells() const { return std::views::iota(CellId{0}, numCells()); }
  size_t numFaces() const { return face_to_nodes.size(); }
  auto faces() const { return std::views::iota(FaceId{0}, numFaces()); }
  size_t numNodes() const { return nbNodes; }
  auto nodes() const { return std::views::iota(NodeId{0}, numNodes()); }
  template <ItemId itemType> constexpr size_t numItems() {
    switch (itemType) {
    case ItemId::cell:
      return numCells();
    case ItemId::face:
      return numFaces();
    case ItemId::node:
      return numNodes();
    default:
      static_assert(false && "Unknown item");
      return 0;
    }
  }

  // Throws std::runtime_error if the faces have more than 2 nodes: what is
  // computed from the shape of the items is not implemented in 3D
  void checkIsNot3D(const char *what) const;

  void buildCellToNodes();
  void buildCellNeighbours();
  void buildBoundFaceIds();

  ItemValues<FaceId> getCellFaces(CellId cellId);
  OrderedItemValues<NodeId> getFaceNodes(CellId cellId, FaceId faceId);
  ItemValues<NodeId> getUnorderedFaceNodes(FaceId faceId) const;
  ItemValues<ItemIdT<ItemId::node>> getCellNodes(CellId cellId);
  ItemValues<CellId> getFaceCells(FaceId faceId) const;
  ItemValues<CellId> getCellNeighbour(CellId cellId);
  size_t amountCellNeighbour(CellId cellId);
  // The cell on the other side of the face, empty if it is a boundary face
  ItemValues<CellId> getOppositeCell(CellId cellId, FaceId faceId) const;
  // The face as a boundary face, empty if it is not on the boundary
  ItemValues<BoundFaceId> getFaceBoundFace(FaceId faceId);

  bool isBoundaryFace(FaceId faceId) const;
  // Built the first time they are requested
  const CellVector<NodeId> &getCellToNodes();
  const CellVector<CellId> &getCellNeighbours();
  // EmptyItem is the second cell of a boundary face
  const FaceArray<CellId> &getFaceToCells() const { return face_to_cells; }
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
