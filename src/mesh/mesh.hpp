#pragma once
#include "mesh/geometry.hpp"
#include "mesh/per_item_value.hpp"
#include "mesh/topology.hpp"
#include <cassert>
#include <memory>
#include <vector>

class Mesh {
private:
  std::shared_ptr<CellValue<double>> m_cell_volumes;
  std::shared_ptr<FaceValue<double>> m_face_surface;

  double _computeVolume(ItemArray<NodeId> nodes) const;

public:
  Geometry geometry;
  Topology topology;

  Mesh() = delete;

  Mesh(Geometry geometry, Topology topology)
      : geometry(geometry), topology(topology) {
    assert(topology.isBuilt());
    assert(geometry.nodes.size() >= topology.numNodes());
  }

  const CellValue<double> cellVolumes();
  const FaceValue<double> faceSurfaces();
};

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<int> amountCells);
