#pragma once
#include "csr.hpp"
#include <vector>

template <int Dim> struct Point {
  double coords[Dim];
};

template <int Dim> class Mesh {
public:
  std::vector<Point<Dim>> nodes;

  // Clean structural objects
  CSR cell_to_nodes;
  CSR cell_to_faces;

  // Fixed size mapping per face
  static constexpr size_t NodesPerFace = (Dim == 1) ? 1 : 2;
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

Mesh<1> createCleanTestMesh1D() {
  Mesh<1> mesh;

  // 4 Nodes in 1D space
  mesh.nodes = {{0.0}, {1.0}, {2.0}, {3.0}};

  // 3 Cells -> Nodes mapping via clean API
  mesh.cell_to_nodes.appendRow({0, 1}); // Cell 0
  mesh.cell_to_nodes.appendRow({1, 2}); // Cell 1
  mesh.cell_to_nodes.appendRow({2, 3}); // Cell 2

  // 4 Faces (Each 1D face points directly to 1 node index)
  mesh.face_node_indices = {0, 1, 2, 3};

  // 3 Cells -> Faces mapping via clean API
  mesh.cell_to_faces.appendRow({0, 1}); // Cell 0 bounded by face 0, 1
  mesh.cell_to_faces.appendRow({1, 2}); // Cell 1 bounded by face 1, 2
  mesh.cell_to_faces.appendRow({2, 3}); // Cell 2 bounded by face 2, 3

  return mesh;
}
