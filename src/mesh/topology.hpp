#pragma once
#include "mesh/dimension.hpp"
#include "mesh/item_id.hpp"
#include "mesh/per_item_array.hpp"
#include <iostream>
#include <memory>

class Topology {

public:
  CellArray<FaceId> cell_to_faces;
  FaceArray<NodeId> face_to_nodes;
  std::shared_ptr<CellArray<NodeId>> cell_to_nodes;
  const int nbNodes;
  const Dimension dimension;

  Topology(Dimension dimension, int nbNodes)
      : nbNodes(nbNodes), dimension(dimension) {}

  size_t numCells() const { return cell_to_faces.size(); }
  size_t numFaces() const { return face_to_nodes.size(); }
  size_t numNodes() const { return nbNodes; }

  void _torm() { (void)dimension; }

  // --- Clean FVM Queries ---

  auto getCellFaces(CellId cellId) { return cell_to_faces[cellId]; }

  auto getFaceNodes(FaceId faceId) { return face_to_nodes[faceId]; }

  auto getCellNodes(CellId cellId) {
    if (cell_to_nodes)
      return (*cell_to_nodes)[cellId];

    cell_to_nodes = std::make_shared<CellArray<NodeId>>();

    for (CellId cellId = 0; cellId < numCells(); cellId++) {
      std::vector<NodeId> nodes;
      for (FaceId faceId : getCellFaces(cellId)) {
        for (NodeId nodeId : getFaceNodes(faceId)) {
          bool alreadyIn = false;
          for (auto cur : nodes) {
            if (cur == nodeId) {
              alreadyIn = true;
              break;
            }
          }
          if (!alreadyIn) {
            nodes.push_back(nodeId);
          }
        }
      }
      cell_to_nodes->appendRow(nodes);
    }
    return (*cell_to_nodes)[cellId];
  }
};
