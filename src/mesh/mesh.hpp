#pragma once

#include "mesh/mesh_items/per_item_value.hpp"
#include "pch.hpp"

class Geometry;
class Coord;
class Topology;

class MeshImpl;
class Mesh {
private:
  std::unique_ptr<MeshImpl> impl;

public:
  Mesh() = delete;
  ~Mesh();

  Mesh(Geometry &geometry, Topology &topology);

  Topology &getTopology();
  Geometry &getGeometry();

  const CellValue<double> cellVolumes();
  const FaceValue<double> faceSurfaces();

  const CellArray<double> cellBarycenters();
  const FaceArray<double> faceBarycenters();

  const FaceArray<double> faceUndirectionnedNormals();
  const Coord faceNormal(const CellId &cellId, FaceId &faceId);
};

Mesh createCartesianGrid(std::vector<double> from, std::vector<double> to,
                         std::vector<size_t> amountCells);
