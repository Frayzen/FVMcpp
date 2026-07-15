#pragma once
#include "mesh/item_id.hpp"
#include "mesh/per_item_array_builder.hpp"
#include "mesh/topology.hpp"
#include <cassert>

class TopologyBuilder {
public:
  const int nbNodes;
  CellArrayBuilder<FaceId> cell_to_faces;
  FaceArrayBuilder<NodeId> face_to_nodes;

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

  Topology build() {
    Topology res(nbNodes);
    res.cell_to_faces = cell_to_faces.build();
    res.face_to_nodes = face_to_nodes.build();
    res.face_to_cells = FaceValue<CellId[2]>(numFaces());
    CellId unspecified = numCells();
    for (FaceId faceId = 0; faceId < numFaces(); faceId++) {
      res.face_to_cells[faceId][0] = unspecified;
      res.face_to_cells[faceId][1] = unspecified;
    }
    for (CellId cellId = 0; cellId < numCells(); cellId++) {
      for (FaceId faceId : res.getCellFaces(cellId)) {
        if (res.face_to_cells[faceId][0] == unspecified)
          res.face_to_cells[faceId][0] = cellId;
        else {
          assert(res.face_to_cells[faceId][1] == unspecified);
          res.face_to_cells[faceId][1] = cellId;
        }
      }
    }
    return res;
  }
};
