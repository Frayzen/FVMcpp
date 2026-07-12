#pragma once
#include "csr.hpp"
#include <cassert>
#include <vector>

class Mesh {
public:
  std::vector<std::vector<double>> nodes;

  // Clean structural objects
  CSR cell_to_faces;
  CSR face_to_nodes;

  std::vector<double> cell_volume;
  std::vector<double> face_volume;

  size_t Dim;
  Mesh() = delete;

  Mesh(int dim) : Dim(dim) { assert(dim >= 1 && dim <= 3); }

  size_t numCells() const { return cell_to_faces.size(); }

  // --- Clean FVM Queries ---

  RowView getCellFaces(size_t cell_idx) const {
    return cell_to_faces.getRow(cell_idx);
  }

  RowView getFaceNodes(size_t face_idx) const {
    return face_to_nodes.getRow(face_idx);
  }
};

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<int> amountCells);
