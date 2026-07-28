#pragma once
#include "mesh.hpp"
#include "mesh/coord.hpp"
#include "mesh/geometry.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/topology/topology.hpp"
#include <memory>

class MeshImpl {
private:
  std::shared_ptr<CellValue<double>> m_cell_volumes;
  std::shared_ptr<FaceValue<double>> m_face_surface;

  std::shared_ptr<CellArray<double>> m_cell_barycenter;
  std::shared_ptr<FaceArray<double>> m_face_barycenter;

  std::shared_ptr<FaceArray<double>> m_face_normals;

  Coord _computeNormal(FaceId faceId, Coord bary) const;

  double _computeVolume(ItemValues<NodeId> nodes) const;
  Coord _computeBarycenter(ItemValues<NodeId> nodes) const;

  Geometry geometry;
  Topology topology;

public:
  Topology &getTopology();
  Geometry &getGeometry();

  MeshImpl() = delete;

  MeshImpl(Geometry &geometry, Topology topology)
      : geometry(geometry), topology(topology) {
    assert(geometry.nodes.size() >= topology.numNodes());
  }

  const CellValue<double> cellVolumes();
  const FaceValue<double> faceSurfaces();

  const CellArray<double> cellBarycenters();
  const FaceArray<double> faceBarycenters();

  const FaceArray<double> faceUndirectionnedNormals();
  const Coord faceNormal(const CellId &cellId, FaceId &faceId);
};
