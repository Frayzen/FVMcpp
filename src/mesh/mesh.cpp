#include "mesh/mesh.hpp"
#include "mesh/coord.hpp"
#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/topology/topology.hpp"
#include "mesh/topology/topology_builder.hpp"
#include <algorithm>
#include <map>
#include <memory>
#include <stdexcept>

const CellValue<double> Mesh::cellVolumes() {
  if (m_cell_volumes)
    return *m_cell_volumes;
  m_cell_volumes = std::make_shared<CellValue<double>>(topology.numCells());
  for (CellId cellId : topology.cells()) {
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

const FaceArray<double> Mesh::faceBarycenters() {
  if (m_face_barycenter)
    return *m_face_barycenter;
  m_face_barycenter = std::make_shared<FaceArray<double>>(topology.numFaces(),
                                                          geometry.dimension);
  for (FaceId faceId = 0; faceId < topology.numFaces(); faceId++) {
    auto res = _computeBarycenter(topology.getUnorderedFaceNodes(faceId));
    for (int i = 0; i < geometry.dimension; i++)
      (*m_face_barycenter)[faceId][i] = res[i];
  }
  return *m_face_barycenter;
};

const CellArray<double> Mesh::cellBarycenters() {
  if (m_cell_barycenter)
    return *m_cell_barycenter;
  m_cell_barycenter = std::make_shared<CellArray<double>>(topology.numCells(),
                                                          geometry.dimension);
  for (CellId cellId = 0; cellId < topology.numCells(); cellId++) {
    auto res = _computeBarycenter(topology.getCellNodes(cellId));
    for (int i = 0; i < geometry.dimension; i++)
      (*m_cell_barycenter)[cellId][i] = res[i];
  }
  return *m_cell_barycenter;
};

const FaceArray<double> Mesh::faceUndirectionnedNormals() {
  if (m_face_normals)
    return *m_face_normals;
  m_face_normals = std::make_shared<FaceArray<double>>(topology.numFaces(),
                                                       geometry.dimension);
  for (FaceId faceId = 0; faceId < topology.numFaces(); faceId++) {
    CellId cellId = topology.getFaceCells(faceId)[0];
    Coord bary = cellBarycenters()[cellId];
    auto res = _computeNormal(faceId, bary);
    for (int i = 0; i < geometry.dimension; i++)
      (*m_face_normals)[faceId][i] = res[i];
  }
  return *m_face_normals;
};

const Coord Mesh::faceNormal(const CellId &cellId, const FaceId &faceId) {
  auto normal = Coord(faceUndirectionnedNormals()[faceId]);
  auto faceCells = topology.getFaceCells(faceId);
  assert(faceCells[0] == cellId || faceCells[1] == cellId);
  auto coeff = (faceCells[0] == cellId) ? 1 : -1;
  return normal * coeff;
}

const Coord Mesh::nodeNormal(const CellId &cellId, const NodeId &nodeId) {
  Coord res(geometry.dimension);
  [[maybe_unused]] bool isAttached = false;
  for (FaceId faceId : topology.getCellFaces(cellId)) {
    auto faceNodes = topology.getUnorderedFaceNodes(faceId);
    for (NodeId faceNode : faceNodes) {
      if (faceNode != nodeId)
        continue;
      res += faceNormal(cellId, faceId) / faceNodes.size;
      isAttached = true;
    }
  }
  assert(isAttached && "The node does not belong to the cell");
  return res;
}

double Mesh::distanceAcross(const CellId &cellId, const FaceId &faceId) {
  const Coord from = cellBarycenters()[cellId];
  auto opposite = topology.getOppositeCell(cellId, faceId);
  if (opposite.size == 0)
    return from.distance(faceBarycenters()[faceId]);
  return from.distance(cellBarycenters()[opposite[0]]);
}

Coord Mesh::_computeNormal(FaceId faceId, Coord bary) const {
  auto nodes = topology.getUnorderedFaceNodes(faceId);
  auto firstCoord = Coord(geometry[nodes[0]]);
  switch (nodes.size) {
  case 1:
    return (firstCoord - bary).normalized();
  case 2: {
    auto secondCoord = geometry[nodes[1]];
    auto faceVec = firstCoord - secondCoord;
    auto center = (firstCoord + secondCoord) / 2;
    auto xval = faceVec.x();
    faceVec.x() = -faceVec.y();
    faceVec.y() = xval;
    if (dot(faceVec, center - bary) < 0)
      faceVec *= -1;
    return faceVec;
  }
  default:
    throw std::runtime_error("3D normals are not implemented");
  }
}

double Mesh::_computeVolume(ItemValues<NodeId> nodes) const {
  double res = 0.0;
  if (nodes.size == 1)
    return 1;
  if (nodes.size == 2)
    return Coord(geometry[nodes[0]]).distance(geometry[nodes[1]]);
  assert(geometry.dimension == Dimension::two);
  for (size_t i = 0; i < nodes.size; ++i) {
    const Coord v1(geometry[nodes[i]]);
    const Coord v2(geometry[nodes[(i + 1) % nodes.size]]);
    res += (v1.x() * v2.y() - v2.x() * v1.y());
  }
  return std::abs(res) * 0.5;
}

Coord Mesh::_computeBarycenter(ItemValues<NodeId> nodes) const {
  Coord res(geometry.dimension);
  for (auto node : nodes) {
    auto add = Coord(geometry[node]);
    res += add;
  }
  return res / nodes.size;
}

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<size_t> amountCells) {
  assert(from.size() == to.size());
  assert(amountCells.size() == to.size());

  Dimension dim = amountCells.size();
  std::vector<int> amountNodes(dim);
  size_t totalNodes = 1;
  for (char d = 0; d < dim; ++d) {
    amountNodes[d] = amountCells[d] + 1;
    totalNodes *= amountNodes[d];
  }
  Geometry geometry(totalNodes, dim);

  TopologyBuilder tbuilder(totalNodes);

  for (size_t node = 0; node < totalNodes; node++) {
    size_t remainingIndex = node;

    for (int d = dim - 1; d >= 0; --d) {
      int nodeGridIdx = remainingIndex % amountNodes[d];
      remainingIndex /= amountNodes[d];

      double fraction = static_cast<double>(nodeGridIdx) / amountCells[d];
      geometry(node, d) = from[d] + fraction * (to[d] - from[d]);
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

    FaceId newFaceId = static_cast<FaceId>(tbuilder.face_to_nodes.size());
    tbuilder.face_to_nodes.appendRow(faceNodes);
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

      tbuilder.cell_to_faces.appendRow({f0, f1});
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

        tbuilder.cell_to_faces.appendRow({f_bottom, f_right, f_top, f_left});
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

          tbuilder.cell_to_faces.appendRow(
              {f_bottom, f_top, f_front, f_back, f_left, f_right});
        }
      }
    }
  }

  Topology topology = tbuilder.build();
  return Mesh(geometry, topology);
}
