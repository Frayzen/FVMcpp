#pragma once
#include "csr.hpp"
#include <cassert>
#include <vector>

class Mesh {
public:
  std::vector<std::vector<double>> nodes;

  // Clean structural objects
  CSR cell_to_nodes;
  CSR cell_to_faces;

  size_t Dim;
  size_t NodesPerFace;
  Mesh() = delete;

  Mesh(int dim) : Dim(dim) {
    assert(dim == 1 || dim == 2 || dim == 3);
    NodesPerFace = Dim + 1;
  }

  // Size mapping per face

  std::vector<size_t> face_node_indices;

  size_t numCells() const { return cell_to_nodes.size(); }
  size_t numFaces() const { return face_node_indices.size() / NodesPerFace; }

  // --- Clean FVM Queries ---

  CSR::RowView getCellNodes(size_t cell_idx) const {
    return cell_to_nodes.getRow(cell_idx);
  }

  CSR::RowView getCellFaces(size_t cell_idx) const {
    return cell_to_faces.getRow(cell_idx);
  }

  // Non-CSR simple view structure for face endpoints
  struct FaceView {
    const size_t *data;
    size_t size;
  };

  FaceView getFaceNodes(size_t face_idx) const {
    return {&face_node_indices[face_idx * NodesPerFace], NodesPerFace};
  }
};
