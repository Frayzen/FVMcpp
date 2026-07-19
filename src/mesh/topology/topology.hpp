#pragma once
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include "mesh/mesh_items/per_item_vector.hpp"
#include "mesh/mesh_items/per_item_vector_builder.hpp"
#include <cassert>
#include <iostream>
#include <memory>

class Topology {
private:
  FaceArray<CellId> face_to_cells;

public:
  CellVector<FaceId> cell_to_faces;
  FaceVector<NodeId> face_to_nodes;

  std::shared_ptr<CellVector<NodeId>> cell_to_nodes;
  const int nbNodes;

  Topology(int nbNodes) : nbNodes(nbNodes) {}

  size_t numCells() const { return cell_to_faces.size(); }
  size_t numFaces() const { return face_to_nodes.size(); }
  size_t numNodes() const { return nbNodes; }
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

  ItemValues<FaceId> getCellFaces(CellId cellId) {
    return cell_to_faces[cellId];
  }

  OrderedItemValues<NodeId> getFaceNodes(CellId cellId, FaceId faceId) {
    auto nodes = face_to_nodes[faceId];
    return OrderedItemValues<NodeId>(nodes, face_to_cells[faceId][0] == cellId);
  }
  ItemValues<NodeId> getUnorderedFaceNodes(FaceId faceId) const {
    return face_to_nodes[faceId];
  }

  ItemValues<ItemIdT<ItemType::node>> getCellNodes(CellId cellId) {
    if (cell_to_nodes)
      return (*cell_to_nodes)[cellId];
    auto ctn_builder = CellVectorBuilder<NodeId>();

    for (CellId cellId = 0; cellId < numCells(); cellId++) {
      std::vector<NodeId> nodes;
      auto cellFaces = getCellFaces(cellId);
      for (FaceId faceId : cellFaces) {
        auto faceNodes = getFaceNodes(cellId, faceId);
        assert(faceNodes.size <= 2 && "Do not support 3d dimension");
        auto start = faceNodes.size - 1;
        for (size_t i = start; i < faceNodes.size; i++)
          nodes.push_back(faceNodes[i]);
      }
      ctn_builder.appendRow(nodes);
    }

    cell_to_nodes = std::make_shared<CellVector<NodeId>>(ctn_builder.build());
    return (*cell_to_nodes)[cellId];
  }

  auto getFaceCells(FaceId faceId) const {
    auto res = face_to_cells[faceId];
    res.size = (res[1] == EmptyItem) ? 1 : 2;
    return res;
  }

  auto getCellNeighbour(CellId cellId, size_t i) {
    auto cells = getFaceCells(getCellFaces(cellId)[i]);
    if (cells[0] == cellId)
      return cells[1];
    return cells[0];
  }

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

inline std::ostream &operator<<(std::ostream &os, Topology &topo) {
  os << "Topology\n";
  os << "========\n";

  os << "Cells     : " << topo.numCells() << '\n';
  os << "Faces     : " << topo.numFaces() << '\n';
  os << "Nodes     : " << topo.numNodes() << "\n\n";

  os << "Cell -> Faces\n";
  for (CellId c = 0; c < topo.numCells(); ++c) {
    os << "  Cell " << c << " : ";
    printRange(os, topo.getCellFaces(c));
    os << '\n';
  }

  os << "\nFace -> Nodes\n";
  for (FaceId f = 0; f < topo.numFaces(); ++f) {
    os << "  Face " << f << " : ";
    printRange(os, topo.getUnorderedFaceNodes(f));
    os << '\n';
  }

  os << "\nCell -> Nodes\n";
  for (CellId c = 0; c < topo.numCells(); ++c) {
    os << "  Cell " << c << " : ";
    printRange(os, topo.getCellNodes(c));
    os << '\n';
  }

  return os;
}
