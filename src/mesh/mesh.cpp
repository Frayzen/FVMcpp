#include "mesh/mesh.hpp"
#include "mesh/item_id.hpp"
#include "mesh/topology.hpp"
#include <algorithm>
#include <iostream>
#include <map>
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
    (*m_face_surface)[faceId] =
        _computeVolume(topology.getUnorderedFaceNodes(faceId));
  }
  return *m_face_surface;
};

double Mesh::_computeVolume(ItemArray<NodeId> nodes) const {
  double res = 0.0;
  switch (geometry.dimension) {
  case Dimension::one:
    assert(nodes.size <= 2);
    if (nodes.size == 1)
      res = 1.0;
    else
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
    assert(false && "dimension unsupported for now");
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

  Topology topology(dim, totalNodes);

  for (size_t node = 0; node < totalNodes; node++) {
    size_t remainingIndex = node;

    for (int d = static_cast<int>(dim) - 1; d >= 0; --d) {
      int nodeGridIdx = remainingIndex % amountNodes[d];
      remainingIndex /= amountNodes[d];

      double fraction = static_cast<double>(nodeGridIdx) / amountCells[d];
      geometry.nodes[node][d] = from[d] + fraction * (to[d] - from[d]);
    }
  }

  auto getFlatNodeIndex = [](const std::vector<int> &coords,
                             const std::vector<int> &amountNodes) -> NodeId {
    size_t idx = 0;
    size_t stride = 1;
    for (int d = static_cast<int>(coords.size()) - 1; d >= 0; --d) {
      idx += coords[d] * stride;
      stride *= amountNodes[d];
    }
    return static_cast<NodeId>(idx);
  };

  std::map<std::vector<NodeId>, FaceId> uniqueFaces;

  auto getOrCreateFace = [&](const std::vector<NodeId> &faceNodes) -> FaceId {
    std::vector<NodeId> key = faceNodes;
    std::sort(key.begin(), key.end());

    auto it = uniqueFaces.find(key);
    if (it != uniqueFaces.end()) {
      return it->second;
    }

    FaceId newFaceId = static_cast<FaceId>(topology.face_to_nodes.size());
    topology.face_to_nodes.appendRow(faceNodes);
    uniqueFaces[key] = newFaceId;
    return newFaceId;
  };

  if (dim == Dimension::one) {
    int nx = amountCells[0];
    for (int i = 0; i < nx; ++i) {
      NodeId n0 = getFlatNodeIndex({i}, amountNodes);
      NodeId n1 = getFlatNodeIndex({i + 1}, amountNodes);

      FaceId f0 = getOrCreateFace({n0});
      FaceId f1 = getOrCreateFace({n1});

      topology.cell_to_faces.appendRow({f0, f1});
    }
  } else if (dim == Dimension::two) {
    int nx = amountCells[0];
    int ny = amountCells[1];

    for (int i = 0; i < nx; ++i) {
      for (int j = 0; j < ny; ++j) {
        NodeId n00 = getFlatNodeIndex({i, j}, amountNodes);
        NodeId n10 = getFlatNodeIndex({i + 1, j}, amountNodes);
        NodeId n11 = getFlatNodeIndex({i + 1, j + 1}, amountNodes);
        NodeId n01 = getFlatNodeIndex({i, j + 1}, amountNodes);

        FaceId f_bottom = getOrCreateFace({n00, n10});
        FaceId f_right = getOrCreateFace({n10, n11});
        FaceId f_top = getOrCreateFace({n11, n01});
        FaceId f_left = getOrCreateFace({n01, n00});

        topology.cell_to_faces.appendRow({f_bottom, f_right, f_top, f_left});
      }
    }
  } else if (dim == Dimension::three) {
    int nx = amountCells[0];
    int ny = amountCells[1];
    int nz = amountCells[2];

    for (int i = 0; i < nx; ++i) {
      for (int j = 0; j < ny; ++j) {
        for (int k = 0; k < nz; ++k) {
          NodeId n000 = getFlatNodeIndex({i, j, k}, amountNodes);
          NodeId n100 = getFlatNodeIndex({i + 1, j, k}, amountNodes);
          NodeId n110 = getFlatNodeIndex({i + 1, j + 1, k}, amountNodes);
          NodeId n010 = getFlatNodeIndex({i, j + 1, k}, amountNodes);
          NodeId n001 = getFlatNodeIndex({i, j, k + 1}, amountNodes);
          NodeId n101 = getFlatNodeIndex({i + 1, j, k + 1}, amountNodes);
          NodeId n111 = getFlatNodeIndex({i + 1, j + 1, k + 1}, amountNodes);
          NodeId n011 = getFlatNodeIndex({i, j + 1, k + 1}, amountNodes);

          FaceId f_bottom = getOrCreateFace({n000, n010, n110, n100});
          FaceId f_top = getOrCreateFace({n001, n101, n111, n011});
          FaceId f_front = getOrCreateFace({n000, n100, n101, n001});
          FaceId f_back = getOrCreateFace({n010, n011, n111, n110});
          FaceId f_left = getOrCreateFace({n000, n001, n011, n010});
          FaceId f_right = getOrCreateFace({n100, n110, n111, n101});

          topology.cell_to_faces.appendRow(
              {f_bottom, f_top, f_front, f_back, f_left, f_right});
        }
      }
    }
  }

  topology.build();

  return Mesh(geometry, topology);
}
