#pragma once
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_vector_builder.hpp"
#include "mesh/topology/topology.hpp"
#include <cassert>

class TopologyBuilder {
public:
  const int nbNodes;
  CellVectorBuilder<FaceId> cell_to_faces;
  FaceVectorBuilder<NodeId> face_to_nodes;

  TopologyBuilder(int nbNodes) : nbNodes(nbNodes) {}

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

  Topology build();
};
