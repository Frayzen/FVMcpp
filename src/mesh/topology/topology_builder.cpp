#include "topology_builder.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/topology/topology.hpp"

Topology TopologyBuilder::build() {
  Topology res(nbNodes);
  res.cell_to_faces = cell_to_faces.build();
  res.face_to_nodes = face_to_nodes.build();
  res.face_to_cells = FaceArray<CellId>(numFaces(), 2);
  for (FaceId faceId = 0; faceId < numFaces(); faceId++) {
    res.face_to_cells[faceId][0] = EmptyItem;
    res.face_to_cells[faceId][1] = EmptyItem;
  }
  for (CellId cellId = 0; cellId < numCells(); cellId++) {
    for (FaceId faceId : res.getCellFaces(cellId)) {
      if (res.face_to_cells[faceId][0] == EmptyItem)
        res.face_to_cells[faceId][0] = cellId;
      else {
        assert(res.face_to_cells[faceId][1] == EmptyItem);
        res.face_to_cells[faceId][1] = cellId;
      }
    }
  }
  return res;
}
