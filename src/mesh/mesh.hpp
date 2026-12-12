#pragma once
#include "mesh/device_mesh.hpp"
#include "mesh/geometry.hpp"
#include "mesh/mesh_items/per_item_value.hpp"
#include "mesh/topology/topology.hpp"
#include <cassert>
#include <memory>
#include <vector>

class Mesh {
private:
  std::shared_ptr<CellValue<double>> m_cell_volumes;
  std::shared_ptr<FaceValue<double>> m_face_surface;

  std::shared_ptr<CellArray<double>> m_cell_barycenter;
  std::shared_ptr<FaceArray<double>> m_face_barycenter;

  std::shared_ptr<FaceArray<double>> m_face_normals;

  // The parts that were already sent to the device
  DeviceMesh m_device;
  unsigned m_device_parts = 0;
  bool m_is_on_device = false;

public:
  Geometry geometry;
  Topology topology;

  Mesh() = delete;

  Mesh(Geometry geometry, Topology topology)
      : geometry(geometry), topology(topology) {
    assert(geometry.nodes.size() >= topology.numNodes());
  }

  const Dimension dimension() const { return geometry.dimension; }

  /*
   * The mesh for the kernels, with the given MeshPart. They are computed and
   * sent to the device the first time they are requested.
   *
   * Like for the functions below, the result is kept: the mesh must not be
   * modified once it has been used.
   */
  DeviceMesh onDevice(unsigned parts);

  const CellValue<double> cellVolumes();
  const FaceValue<double> faceSurfaces();

  const CellArray<double> cellBarycenters();
  const FaceArray<double> faceBarycenters();

  const FaceArray<double> faceUndirectionnedNormals();

  // Outward normal of a face of the cell, its length is the face surface
  const Coord faceNormal(const CellId &cellId, const FaceId &faceId);

  // Outward normal of the cell at one of its nodes. Each face of the cell
  // shares its normal equally between its nodes: in 2D, this is the sum of the
  // normals of the 2 faces attached to the node, divided by 2.
  const Coord nodeNormal(const CellId &cellId, const NodeId &nodeId);

  // Distance between the barycenters of the cells on each side of the face, or
  // to the barycenter of the face itself if it is on the boundary
  double distanceAcross(const CellId &cellId, const FaceId &faceId);
};

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<size_t> amountCells);
