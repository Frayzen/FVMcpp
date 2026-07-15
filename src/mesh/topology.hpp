#pragma once
#include "mesh/item_id.hpp"
#include "mesh/per_item_array.hpp"
#include "mesh/per_item_array_builder.hpp"
#include "mesh/per_item_value.hpp"
#include <cassert>
#include <memory>

class Topology {
private:
  FaceValue<CellId[2]> face_to_cells;

public:
  CellArray<FaceId> cell_to_faces;
  FaceArray<NodeId> face_to_nodes;

  std::shared_ptr<CellArray<NodeId>> cell_to_nodes;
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

  auto getCellFaces(CellId cellId) { return cell_to_faces[cellId]; }

  OrderedItemArray<NodeId> getFaceNodes(CellId cellId, FaceId faceId) {
    auto nodes = face_to_nodes[faceId];
    return OrderedItemArray<NodeId>(nodes, face_to_cells[faceId][0] == cellId);
  }
  auto getUnorderedFaceNodes(FaceId faceId) { return face_to_nodes[faceId]; }

  auto getCellNodes(CellId cellId) {
    if (cell_to_nodes)
      return (*cell_to_nodes)[cellId];
    auto ctn_builder = CellArrayBuilder<NodeId>();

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

    cell_to_nodes = std::make_shared<CellArray<NodeId>>(ctn_builder.build());
    return (*cell_to_nodes)[cellId];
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
