#include "mesh/mesh.hpp"
#include "mesh/item_id.hpp"
#include "mesh/topology.hpp"
#include <iostream>
#include <memory>

const CellValue<double> Mesh::cellVolumes() {
  if (m_cell_volumes)
    return *m_cell_volumes;
  m_cell_volumes = std::make_shared<CellValue<double>>(topology.numCells());
  for (CellId cellId = 0; cellId < topology.numCells(); cellId++) {
    (*m_cell_volumes)[cellId] = _computeVolume(topology.getCellNodes(cellId));
  }
  return *m_cell_volumes;
};

const FaceValue<double> Mesh::faceSurfaces() {
  if (m_face_surface)
    return *m_face_surface;
  m_face_surface = std::make_shared<FaceValue<double>>(topology.numFaces());
  for (FaceId faceId = 0; faceId < topology.numFaces(); faceId++) {
    (*m_face_surface)[faceId] = _computeVolume(topology.getFaceNodes(faceId));
  }
  return *m_face_surface;
};

double Mesh::_computeVolume(ItemArray<NodeId> nodes) const {
  double res = 0.0;
  switch (geometry.dimension) {
  case Dimension::one:
    res = std::abs(geometry[nodes[0]].x() - geometry[nodes[1]].x());
    break;
  case Dimension::two: {
    for (size_t i = 0; i < nodes.size; ++i) {
      const auto &v1 = geometry[nodes[i]];
      const auto &v2 = geometry[nodes[(i + 1) % nodes.size]];
      res += (v1.x() * v2.y() - v2.x() * v1.y());
    }
    res = std::abs(res) * 0.5;
    break;
  }
  default:
    assert(false && "thid dimension unsupported for now");
    break;
  }
  return res;
}

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<int> amountCells) {
  Geometry geometry(toDimension(amountCells.size()));

  Dimension dim = geometry.dimension;
  std::vector<int> amountNodes(dim);
  size_t totalNodes = 1;
  for (char d = 0; d < dim; ++d) {
    amountNodes[d] = amountCells[d] + 1;
    totalNodes *= amountNodes[d];
  }
  geometry.nodes.resize(totalNodes, std::vector<double>(dim));

  Topology topology(geometry.dimension, totalNodes);

  // Helper to convert multi-dimensional node index to flat index
  auto getNodeIndex = [&](const std::vector<int> &coords) {
    size_t idx = 0;
    size_t stride = 1;
    for (char d = 0; d < dim; ++d) {
      idx += coords[d] * stride;
      stride *= amountNodes[d];
    }
    return idx;
  };

  // Fill node coordinates
  std::vector<int> currentCoords(dim, 0);
  for (size_t i = 0; i < totalNodes; ++i) {
    for (char d = 0; d < dim; ++d) {
      double delta = (to[d] - from[d]) / amountCells[d];
      geometry.nodes[i][d] = from[d] + currentCoords[d] * delta;
    }
    // Increment multi-dimensional index
    for (char d = 0; d < dim; ++d) {
      currentCoords[d]++;
      if (currentCoords[d] < amountNodes[d])
        break;
      currentCoords[d] = 0;
    }
  }

  // 2. Define Faces and track them
  // Face tracking keys: We categorize faces by their normal direction
  // (dimension 'd') and their lowest multi-dimensional node grid coordinate.
  size_t totalCells = 1;
  for (char d = 0; d < dim; ++d)
    totalCells *= amountCells[d];

  // Temporary layout to map structured grid faces to a unique global face ID
  // face_ids[d][flat_grid_coord]
  std::vector<std::vector<size_t>> face_ids(dim);
  size_t face_counter = 0;

  for (char d = 0; d < dim; ++d) {
    std::vector<int> face_counts = amountCells;
    face_counts[d] = amountNodes[d]; // One extra face layer along dimension d

    size_t local_face_count = 1;
    for (int c : face_counts)
      local_face_count *= c;
    face_ids[d].resize(local_face_count);

    auto getFaceGridIndex = [&](const std::vector<int> &coords) {
      size_t idx = 0;
      size_t stride = 1;
      for (char i = 0; i < dim; ++i) {
        idx += coords[i] * stride;
        stride *= face_counts[i];
      }
      return idx;
    };

    std::vector<int> f_coord(dim, 0);
    for (size_t i = 0; i < local_face_count; ++i) {
      face_ids[d][getFaceGridIndex(f_coord)] = face_counter++;

      // Build face_to_nodes directly here
      std::vector<NodeId> f_nodes;
      if (dim == 1) {
        f_nodes.push_back(getNodeIndex(f_coord));
      } else if (dim == 2) {
        int perp_d = (d + 1) % 2;
        std::vector<int> n_coord = f_coord;
        f_nodes.push_back(getNodeIndex(n_coord));
        n_coord[perp_d]++;
        f_nodes.push_back(getNodeIndex(n_coord));
      } else if (dim == 3) {
        int d1 = (d + 1) % 3;
        int d2 = (d + 2) % 3;
        std::vector<int> n = f_coord;
        f_nodes.push_back(getNodeIndex(n));
        n[d1]++;
        f_nodes.push_back(getNodeIndex(n));
        n[d2]++;
        f_nodes.push_back(getNodeIndex(n));
        n[d1]--;
        f_nodes.push_back(getNodeIndex(n));
      }
      topology.face_to_nodes.appendRow(f_nodes);

      // Increment face coordinate loop
      for (char j = 0; j < dim; ++j) {
        f_coord[j]++;
        if (f_coord[j] < face_counts[j])
          break;
        f_coord[j] = 0;
      }
    }
  }

  std::vector<int> c_coord(dim, 0);
  for (size_t i = 0; i < totalCells; ++i) {
    std::vector<FaceId> cell_faces;

    // Every cell is bound by 2 * dim faces
    for (char d = 0; d < dim; ++d) {
      std::vector<int> face_counts = amountCells;
      face_counts[d] = amountNodes[d];

      auto getFaceGridIndex = [&](const std::vector<int> &coords) {
        size_t idx = 0;
        size_t stride = 1;
        for (char j = 0; j < dim; ++j) {
          idx += coords[j] * stride;
          stride *= face_counts[j];
        }
        return idx;
      };

      // Left/Bottom/Back face (same coordinate index as cell)
      std::vector<int> lower_f = c_coord;
      cell_faces.push_back(face_ids[d][getFaceGridIndex(lower_f)]);

      // Right/Top/Front face (coordinate index + 1 in dimension d)
      std::vector<int> upper_f = c_coord;
      upper_f[d]++;
      cell_faces.push_back(face_ids[d][getFaceGridIndex(upper_f)]);
    }

    topology.cell_to_faces.appendRow(cell_faces);

    // Increment cell coordinate loop
    for (char d = 0; d < dim; ++d) {
      c_coord[d]++;
      if (c_coord[d] < amountCells[d])
        break;
      c_coord[d] = 0;
    }
  }

  return Mesh(geometry, topology);
}
