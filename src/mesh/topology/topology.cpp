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

void Topology::buildCellToNodes() {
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
  cell_to_nodes = CellVector<NodeId>(ctn_builder.build());
}

ItemValues<NodeId> Topology::getCellNodes(CellId cellId) {
  // Only build once: the assembler keeps pointers to the lists it iterates on
  if (cell_to_nodes.size() == 0) // TODO: fix cause that should be on GPU
    buildCellToNodes();
  return cell_to_nodes[cellId];
}

ItemValues<CellId> Topology::getFaceCells(FaceId faceId) const {
  auto res = face_to_cells[faceId];
  res.size = (res[1] == EmptyItem) ? 1 : 2;
  return res;
}

ItemValues<CellId> Topology::getOppositeCell(CellId cellId,
                                             FaceId faceId) const {
  auto cells = face_to_cells[faceId];
  assert(cells[0] == cellId || cells[1] == cellId);
  const size_t position = cells[0] == cellId ? 1 : 0;
  ItemValues<CellId> res(
      Kokkos::subview(cells.view, Kokkos::pair(position, position + 1)));
  res.size = (res[0] == EmptyItem) ? 0 : 1;
  return res;
}

void Topology::buildCellNeighbours() {
  auto ctn_builder = CellVectorBuilder<CellId>();
  for (CellId cellId = 0; cellId < numCells(); cellId++) {
    std::vector<CellId> neighbours;
    auto cellFaces = getCellFaces(cellId);
    for (auto face : cellFaces) {
      auto cells = getFaceCells(face);
      if (cells[0] == cellId && cells[1] != EmptyItem)
        neighbours.push_back(cells[1]);
      if (cells[1] == cellId)
        neighbours.push_back(cells[0]);
    }
    ctn_builder.appendRow(neighbours);
  }
  cell_neighbours = CellVector<CellId>(ctn_builder.build());
}

ItemValues<CellId> Topology::getCellNeighbour(CellId cellId) {
  if (cell_neighbours.size() == 0) // TODO: fix cause that should be on GPU
    buildCellNeighbours();
  return cell_neighbours[cellId];
}

void Topology::buildBoundFaceIds() {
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
  buildBoundFaceIds();
  return *face_to_bound_face;
}
const BoundFaceValue<FaceId> &Topology::getBoundFaceToFace() {
  buildBoundFaceIds();
  return *bound_face_to_face;
}

ItemValues<BoundFaceId> Topology::getFaceBoundFace(FaceId faceId) {
  buildBoundFaceIds();
  ItemValues<BoundFaceId> res(Kokkos::subview(
      face_to_bound_face->data, static_cast<size_t>(faceId), Kokkos::ALL));
  res.size = isBoundaryFace(faceId) ? 1 : 0;
  return res;
}

bool Topology::isBoundaryFace(FaceId f) const {
  return face_to_cells[f][1] == EmptyItem;
}

size_t Topology::numBoundaryFaces() {
  buildBoundFaceIds();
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
