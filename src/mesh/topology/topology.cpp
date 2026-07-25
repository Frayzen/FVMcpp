#include "topology.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_vector_builder.hpp"
ItemValues<FaceId> Topology::getCellFaces(CellId cellId) {
  return cell_to_faces[cellId];
}

OrderedItemValues<NodeId> Topology::getFaceNodes(CellId cellId, FaceId faceId) {
  auto nodes = face_to_nodes[faceId];
  return OrderedItemValues<NodeId>(nodes, face_to_cells[faceId][0] == cellId);
}
ItemValues<NodeId> Topology::getUnorderedFaceNodes(FaceId faceId) const {
  return face_to_nodes[faceId];
}

ItemValues<ItemIdT<ItemType::node>> Topology::getCellNodes(CellId cellId) {
  if (cell_to_nodes)
    return (*cell_to_nodes)[cellId];
  auto ctn_builder = CellVectorBuilder<NodeId>();

  for (CellId cellId = 0; cellId < numCells(); cellId++) {
    std::vector<NodeId> nodes;
    auto cellFaces = getCellFaces(cellId);
    for (FaceId faceId : cellFaces) {
      auto faceNodes = getFaceNodes(cellId, faceId);
      assert(faceNodes.size <= 2 && "Do not support 3d dimension");
      auto start = faceNodes.size - 1;
      for (size_t i = start; i < faceNodes.size; i++)
        nodes.push_back(faceNodes[i]);
    }
    ctn_builder.appendRow(nodes);
  }

  cell_to_nodes = std::make_shared<CellVector<NodeId>>(ctn_builder.build());
  return (*cell_to_nodes)[cellId];
}

ItemValues<CellId> Topology::getFaceCells(FaceId faceId) const {
  auto res = face_to_cells[faceId];
  res.size = (res[1] == EmptyItem) ? 1 : 2;
  return res;
}

CellId Topology::getCellNeighbour(CellId cellId, size_t i) {
  auto cells = getFaceCells(getCellFaces(cellId)[i]);
  if (cells[0] == cellId)
    return cells[1];
  return cells[0];
}

void Topology::_buildBoundFaceIds() {
  if (face_to_bound_face && bound_face_to_face)
    return;
  size_t nbBoundary = 0;
  face_to_bound_face = std::make_shared<FaceValue<BoundFaceId>>(numFaces());
  for (FaceId f : faces()) {
    if (isBoundaryFace(f))
      nbBoundary++;
    (*face_to_bound_face)[f] = EmptyItem;
  }
  BoundFaceId cur = 0;
  bound_face_to_face = std::make_shared<BoundFaceValue<FaceId>>(nbBoundary);
  for (FaceId f : faces()) {
    if (isBoundaryFace(f)) {
      (*face_to_bound_face)[f] = cur;
      (*bound_face_to_face)[cur] = f;
      cur++;
    }
  }
};

const FaceValue<BoundFaceId> &Topology::getFaceToBoundFace() {
  _buildBoundFaceIds();
  return *face_to_bound_face;
}
const BoundFaceValue<FaceId> &Topology::getBoundFaceToFace() {
  _buildBoundFaceIds();
  return *bound_face_to_face;
}

bool Topology::isBoundaryFace(FaceId f) const {
  return face_to_cells[f][1] == EmptyItem;
}

size_t Topology::numBoundaryFaces() {
  _buildBoundFaceIds();
  return bound_face_to_face->size();
}

std::ostream &operator<<(std::ostream &os, Topology &topo) {
  os << "Topology\n";
  os << "========\n";

  os << "Cells     : " << topo.numCells() << '\n';
  os << "Faces     : " << topo.numFaces() << '\n';
  os << "Nodes     : " << topo.numNodes() << "\n\n";

  os << "Cell -> Faces\n";
  for (CellId c : topo.cells()) {
    os << "  Cell " << c << " : ";
    printRange(os, topo.getCellFaces(c));
    os << '\n';
  }

  os << "\nFace -> Nodes\n";
  for (FaceId f : topo.faces()) {
    os << "  Face " << f << " : ";
    printRange(os, topo.getUnorderedFaceNodes(f));
    os << '\n';
  }

  os << "\nCell -> Nodes\n";
  for (CellId c : topo.cells()) {
    os << "  Cell " << c << " : ";
    printRange(os, topo.getCellNodes(c));
    os << '\n';
  }

  return os;
}
