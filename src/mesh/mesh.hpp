#pragma once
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

  Coord _computeNormal(FaceId faceId, Coord bary) const;

  double _computeVolume(ItemValues<NodeId> nodes) const;
  Coord _computeBarycenter(ItemValues<NodeId> nodes) const;

public:
  Geometry geometry;
  Topology topology;

  Mesh() = delete;

  Mesh(Geometry geometry, Topology topology)
      : geometry(geometry), topology(topology) {
    assert(geometry.nodes.size() >= topology.numNodes());
  }

  const Dimension dimension() const { return geometry.dimension; }

  const CellValue<double> cellVolumes();
  const FaceValue<double> faceSurfaces();

  const CellArray<double> cellBarycenters();
  const FaceArray<double> faceBarycenters();

  const FaceArray<double> faceUndirectionnedNormals();
  const Coord faceNormal(const CellId &cellId, FaceId &faceId);
};

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<size_t> amountCells);
