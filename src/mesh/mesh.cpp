#include "mesh_impl.hpp"

Mesh::Mesh(Geometry &geometry, Topology &topology)
    : impl(std::make_unique<MeshImpl>(geometry, topology)) {};
Mesh::~Mesh() = default;

Topology &Mesh::getTopology() { return impl->getTopology(); }
Geometry &Mesh::getGeometry() { return impl->getGeometry(); }

const CellValue<double> Mesh::cellVolumes() { return impl->cellVolumes(); }
const FaceValue<double> Mesh::faceSurfaces() { return impl->faceSurfaces(); }

const CellArray<double> Mesh::cellBarycenters() {
  return impl->cellBarycenters();
}
const FaceArray<double> Mesh::faceBarycenters() {
  return impl->faceBarycenters();
}

const FaceArray<double> Mesh::faceUndirectionnedNormals() {
  return impl->faceUndirectionnedNormals();
}
const Coord Mesh::faceNormal(const CellId &cellId, FaceId &faceId) {
  return impl->faceNormal(cellId, faceId);
}
