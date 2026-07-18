#include "mesh/topology_builder.hpp"

Topology TopologyBuilder::build() {
  Topology res(nbNodes);
  res.cell_to_faces = cell_to_faces.build();
  res.face_to_nodes = face_to_nodes.build();
  res.face_to_cells = FaceArray<CellId>(numFaces(), 2);
  CellId unspecified = numCells();
  for (FaceId faceId = 0; faceId < numFaces(); faceId++) {
    res.face_to_cells[faceId][0] = unspecified;
    res.face_to_cells[faceId][1] = unspecified;
  }
  for (CellId cellId = 0; cellId < numCells(); cellId++) {
    for (FaceId faceId : res.getCellFaces(cellId)) {
      if (res.face_to_cells[faceId][0] == unspecified)
        res.face_to_cells[faceId][0] = cellId;
      else {
        assert(res.face_to_cells[faceId][1] == unspecified);
        res.face_to_cells[faceId][1] = cellId;
      }
    }
  }
  return res;
}
