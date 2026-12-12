#include "mesh/mesh.hpp"
#include "mesh/coord.hpp"
#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/topology/topology.hpp"
#include "mesh/topology/topology_builder.hpp"
#include <algorithm>
#include <map>
#include <memory>

/*
 * Length, surface... of the polygon made of some nodes. The kernels below are
 * free functions: a lambda for the GPU cannot be in a private member function,
 * and would capture `this`, which is on the host.
 */
static KOKKOS_FUNCTION double computeVolume(const DeviceView<double **> &coords,
                                            const DeviceLists<NodeId> &nodes,
                                            size_t item) {
  const size_t begin = nodes.begin(item), size = nodes.end(item) - begin;
  if (size == 1)
    return 1;
  if (size == 2)
    return coordAt(coords, nodes.id(begin))
        .distance(coordAt(coords, nodes.id(begin + 1)));
  KOKKOS_ASSERT(coords.extent(1) == 2); // not implemented in 3D
  double res = 0;
  for (size_t i = 0; i < size; i++) {
    const Coord v1 = coordAt(coords, nodes.id(begin + i));
    const Coord v2 = coordAt(coords, nodes.id(begin + (i + 1) % size));
    res += v1.x() * v2.y() - v2.x() * v1.y();
  }
  return Kokkos::abs(res) * 0.5;
}

static HostView<double **> computeVolumes(const DeviceView<double **> &coords,
                                          const DeviceLists<NodeId> &nodes,
                                          size_t amountItems) {
  DeviceView<double **> res("volumes", amountItems, 1);
  Kokkos::parallel_for(
      "Mesh::volumes", amountItems, KOKKOS_LAMBDA(const size_t item) {
        res(item, 0) = computeVolume(coords, nodes, item);
      });
  return toHost(res);
}

static HostView<double **>
computeBarycenters(const DeviceView<double **> &coords,
                   const DeviceLists<NodeId> &nodes, size_t amountItems) {
  const size_t dimension = coords.extent(1);
  DeviceView<double **> res("barycenters", amountItems, dimension);
  Kokkos::parallel_for(
      "Mesh::barycenters", amountItems, KOKKOS_LAMBDA(const size_t item) {
        const size_t begin = nodes.begin(item), end = nodes.end(item);
        for (size_t d = 0; d < dimension; d++) {
          double sum = 0;
          for (size_t i = begin; i < end; i++)
            sum += coords(nodes.id(i), d);
          res(item, d) = sum / (end - begin);
        }
      });
  return toHost(res);
}

// Normal of a face pointing away from bary, its length is the face surface
static KOKKOS_FUNCTION Coord computeNormal(const DeviceMesh &mesh, size_t face,
                                           const Coord &bary) {
  const size_t begin = mesh.faceNodes.begin(face);
  const Coord first = coordAt(mesh.nodes, mesh.faceNodes.id(begin));
  if (mesh.faceNodes.end(face) - begin == 1)
    return (first - bary).normalized();
  const Coord second = coordAt(mesh.nodes, mesh.faceNodes.id(begin + 1));
  const Coord along = first - second;
  Coord res(along.dimension);
  res.x() = -along.y();
  res.y() = along.x();
  if (dot(res, (first + second) / 2 - bary) < 0)
    res *= -1;
  return res;
}

static HostView<double **> computeNormals(const DeviceMesh &mesh,
                                          size_t amountFaces) {
  const size_t dimension = mesh.nodes.extent(1);
  DeviceView<double **> res("normals", amountFaces, dimension);
  Kokkos::parallel_for(
      "Mesh::normals", amountFaces, KOKKOS_LAMBDA(const size_t face) {
        const Coord normal = computeNormal(
            mesh, face, coordAt(mesh.cellBarycenters, mesh.faceCells(face, 0)));
        for (size_t d = 0; d < dimension; d++)
          res(face, d) = normal[d];
      });
  return toHost(res);
}

const CellValue<double> Mesh::cellVolumes() {
  if (!m_cell_volumes) {
    const DeviceMesh mesh = onDevice(MeshCellNodes);
    m_cell_volumes = std::make_shared<CellValue<double>>(
        computeVolumes(mesh.nodes, mesh.cellNodes, topology.numCells()));
  }
  return *m_cell_volumes;
};

const FaceValue<double> Mesh::faceSurfaces() {
  if (!m_face_surface) {
    topology.checkIsNot3D("The surfaces of the faces are");
    const DeviceMesh mesh = onDevice(0);
    m_face_surface = std::make_shared<FaceValue<double>>(
        computeVolumes(mesh.nodes, mesh.faceNodes, topology.numFaces()));
  }
  return *m_face_surface;
};

const FaceArray<double> Mesh::faceBarycenters() {
  if (!m_face_barycenter) {
    const DeviceMesh mesh = onDevice(0);
    m_face_barycenter = std::make_shared<FaceArray<double>>(
        computeBarycenters(mesh.nodes, mesh.faceNodes, topology.numFaces()));
  }
  return *m_face_barycenter;
};

const CellArray<double> Mesh::cellBarycenters() {
  if (!m_cell_barycenter) {
    const DeviceMesh mesh = onDevice(MeshCellNodes);
    m_cell_barycenter = std::make_shared<CellArray<double>>(
        computeBarycenters(mesh.nodes, mesh.cellNodes, topology.numCells()));
  }
  return *m_cell_barycenter;
};

const FaceArray<double> Mesh::faceUndirectionnedNormals() {
  if (!m_face_normals) {
    topology.checkIsNot3D("The normals are");
    m_face_normals = std::make_shared<FaceArray<double>>(
        computeNormals(onDevice(MeshCellBarycenters), topology.numFaces()));
  }
  return *m_face_normals;
};

DeviceMesh Mesh::onDevice(unsigned parts) {
  if (!m_is_on_device) {
    m_device.nodes = toDevice(geometry.nodes);
    m_device.cellFaces = topology.cell_to_faces;
    m_device.faceNodes = topology.face_to_nodes;
    m_device.faceCells = toDevice(topology.getFaceToCells().data);
    m_is_on_device = true;
  }
  auto isMissing = [&](MeshPart part) {
    return (parts & part) && !(m_device_parts & part);
  };
  // Some parts are computed from others, so this function may be called again
  // by the ones below: a part is only marked once it is ready
  if (isMissing(MeshCellNodes)) {
    m_device.cellNodes = topology.getCellToNodes();
    m_device_parts |= MeshCellNodes;
  }
  if (isMissing(MeshCellNeighbours)) {
    m_device.cellNeighbours = topology.getCellNeighbours();
    m_device_parts |= MeshCellNeighbours;
  }
  if (isMissing(MeshBoundaryFaces)) {
    m_device.faceToBoundary = toDevice(topology.getFaceToBoundFace().data);
    m_device.boundaryToFace = toDevice(topology.getBoundFaceToFace().data);
    m_device_parts |= MeshBoundaryFaces;
  }
  if (isMissing(MeshCellVolumes)) {
    m_device.cellVolumes = toDevice(cellVolumes().data);
    m_device_parts |= MeshCellVolumes;
  }
  if (isMissing(MeshFaceSurfaces)) {
    m_device.faceSurfaces = toDevice(faceSurfaces().data);
    m_device_parts |= MeshFaceSurfaces;
  }
  if (isMissing(MeshCellBarycenters)) {
    m_device.cellBarycenters = toDevice(cellBarycenters().data);
    m_device_parts |= MeshCellBarycenters;
  }
  if (isMissing(MeshFaceBarycenters)) {
    m_device.faceBarycenters = toDevice(faceBarycenters().data);
    m_device_parts |= MeshFaceBarycenters;
  }
  if (isMissing(MeshFaceNormals)) {
    m_device.faceNormals = toDevice(faceUndirectionnedNormals().data);
    m_device_parts |= MeshFaceNormals;
  }
  return m_device;
}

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
