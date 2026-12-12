#pragma once

#include "mesh/coord.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_vector.hpp"
#include "utils/memory.hpp"

// What a kernel reads from the mesh, see Mesh::onDevice. Use `|` for several.
enum MeshPart : unsigned {
  MeshCellNodes = 1 << 0,
  MeshCellNeighbours = 1 << 1,
  MeshBoundaryFaces = 1 << 2,
  MeshCellVolumes = 1 << 3,
  MeshFaceSurfaces = 1 << 4,
  MeshCellBarycenters = 1 << 5,
  MeshFaceBarycenters = 1 << 6,
  MeshFaceNormals = 1 << 7,
};

// A PerItemVector in the memory of the device: one list per item
template <typename DataType> struct DeviceLists {
  DeviceView<size_t *> offsets;
  DeviceView<DataType *> data;

  DeviceLists() = default;
  template <ItemId itemType>
  DeviceLists(const PerItemVector<itemType, DataType> &lists)
      : offsets(toDevice(lists.offsets)), data(toDevice(lists.data)) {}

  // The list of an item is id(begin(item)), ..., id(end(item) - 1)
  KOKKOS_FUNCTION size_t begin(size_t item) const { return offsets(item); }
  KOKKOS_FUNCTION size_t end(size_t item) const { return offsets(item + 1); }
  // As an integer, since a view cannot be read with a typed id
  KOKKOS_FUNCTION size_t id(size_t position) const { return data(position); }
};

// Row of an array of coordinates
KOKKOS_INLINE_FUNCTION Coord coordAt(const DeviceView<double **> &coords,
                                     size_t row) {
  double res[3] = {0, 0, 0};
  for (size_t d = 0; d < coords.extent(1); d++)
    res[d] = coords(row, d);
  return Coord(res, static_cast<int>(coords.extent(1)));
}

/*
 * The mesh, as it is read by the kernels. It must be captured by copy, which
 * only copies the handles of the arrays.
 *
 * The views of the parts that were not requested to Mesh::onDevice are empty.
 */
struct DeviceMesh {
  // Always there
  DeviceView<double **> nodes;
  DeviceLists<FaceId> cellFaces;
  DeviceLists<NodeId> faceNodes;
  DeviceView<CellId **> faceCells; // the second is EmptyItem on the boundary

  DeviceLists<NodeId> cellNodes;
  DeviceLists<CellId> cellNeighbours;
  DeviceView<BoundFaceId **> faceToBoundary; // EmptyItem if it is not on it
  DeviceView<FaceId **> boundaryToFace;
  DeviceView<double **> cellVolumes;
  DeviceView<double **> faceSurfaces;
  DeviceView<double **> cellBarycenters;
  DeviceView<double **> faceBarycenters;
  DeviceView<double **> faceNormals; // go out of the first cell of the face

  KOKKOS_FUNCTION bool isBoundary(size_t face) const {
    return faceCells(face, 1) == EmptyItem;
  }

  // Needs MeshBoundaryFaces
  KOKKOS_FUNCTION size_t faceOfBoundary(size_t boundary) const {
    return boundaryToFace(boundary, 0);
  }

  // The functions below do the same as the ones of Mesh and Topology

  // Position in the second dimension of faceCells
  KOKKOS_FUNCTION size_t oppositeSide(size_t cell, size_t face) const {
    KOKKOS_ASSERT(faceCells(face, 0) == cell || faceCells(face, 1) == cell);
    return faceCells(face, 0) == cell ? 1 : 0;
  }

  // Needs MeshFaceNormals
  KOKKOS_FUNCTION double faceNormal(size_t cell, size_t face,
                                    size_t component) const {
    return oppositeSide(cell, face) == 1 ? faceNormals(face, component)
                                         : -faceNormals(face, component);
  }

  // Needs MeshFaceNormals
  KOKKOS_FUNCTION double nodeNormal(size_t cell, size_t node,
                                    size_t component) const {
    double res = 0;
    for (size_t i = cellFaces.begin(cell); i < cellFaces.end(cell); i++) {
      const size_t face = cellFaces.id(i);
      const size_t begin = faceNodes.begin(face), end = faceNodes.end(face);
      for (size_t n = begin; n < end; n++)
        if (faceNodes.id(n) == node)
          res += faceNormal(cell, face, component) / (end - begin);
    }
    return res;
  }

  // Needs MeshCellBarycenters and MeshFaceBarycenters
  KOKKOS_FUNCTION double distanceAcross(size_t cell, size_t face) const {
    const size_t opposite = faceCells(face, oppositeSide(cell, face));
    const Coord from = coordAt(cellBarycenters, cell);
    return from.distance(opposite == EmptyItem
                             ? coordAt(faceBarycenters, face)
                             : coordAt(cellBarycenters, opposite));
  }
};
