#include "topology.hpp"
#include "mesh/device_mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include <stdexcept>
#include <string>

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

// In the functions below, the kernels only read local variables: they cannot
// use the members of the topology, which are on the host

void Topology::checkIsNot3D(const char *what) const {
  // A kernel cannot throw, so this has to be checked before
  const DeviceLists<NodeId> faceNodes = face_to_nodes;
  size_t mostNodes = 0;
  Kokkos::parallel_reduce(
      "Topology::mostFaceNodes", numFaces(),
      KOKKOS_LAMBDA(const size_t face, size_t &most) {
        most = Kokkos::max(most, faceNodes.end(face) - faceNodes.begin(face));
      },
      Kokkos::Max<size_t>(mostNodes));
  if (mostNodes > 2)
    throw std::runtime_error(std::string(what) + " not implemented in 3D");
}

void Topology::buildCellToNodes() {
  checkIsNot3D("The nodes of the cells are");
  // Each face gives its first node, when going around the cell
  const DeviceLists<FaceId> cellFaces = cell_to_faces;
  const DeviceLists<NodeId> faceNodes = face_to_nodes;
  const DeviceView<CellId **> faceCells = toDevice(face_to_cells.data);
  DeviceView<NodeId *> nodes("cellNodes", cell_to_faces.data.size());
  Kokkos::parallel_for(
      "Topology::cellNodes", numCells(), KOKKOS_LAMBDA(const size_t cell) {
        for (size_t i = cellFaces.begin(cell); i < cellFaces.end(cell); i++) {
          const size_t face = cellFaces.id(i);
          const size_t begin = faceNodes.begin(face);
          const size_t last = faceNodes.end(face) - 1;
          KOKKOS_ASSERT(last - begin < 2); // 3D is not supported
          // The nodes of a face are ordered for its first cell
          nodes(i) = faceNodes.data(faceCells(face, 0) == cell ? begin : last);
        }
      });
  // As many nodes as faces
  cell_to_nodes = CellVector<NodeId>(cell_to_faces.offsets, toHost(nodes));
}

const CellVector<NodeId> &Topology::getCellToNodes() {
  if (cell_to_nodes.size() == 0)
    buildCellToNodes();
  return cell_to_nodes;
}

ItemValues<NodeId> Topology::getCellNodes(CellId cellId) {
  return getCellToNodes()[cellId];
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
  const DeviceLists<FaceId> cellFaces = cell_to_faces;
  const DeviceView<CellId **> faceCells = toDevice(face_to_cells.data);

  // The size of each list must be known before filling them in parallel
  DeviceView<size_t *> offsets("neighbourOffsets", numCells() + 1);
  size_t total = 0;
  Kokkos::parallel_scan(
      "Topology::countNeighbours", numCells(),
      KOKKOS_LAMBDA(const size_t cell, size_t &sum, const bool isFinal) {
        for (size_t i = cellFaces.begin(cell); i < cellFaces.end(cell); i++)
          if (faceCells(cellFaces.id(i), 1) != EmptyItem)
            sum++;
        if (isFinal)
          offsets(cell + 1) = sum;
      },
      total);

  DeviceView<CellId *> neighbours("neighbours", total);
  Kokkos::parallel_for(
      "Topology::neighbours", numCells(), KOKKOS_LAMBDA(const size_t cell) {
        size_t position = offsets(cell);
        for (size_t i = cellFaces.begin(cell); i < cellFaces.end(cell); i++) {
          const size_t face = cellFaces.id(i);
          if (faceCells(face, 1) != EmptyItem)
            neighbours(position++) = faceCells(face, 0) == cell
                                         ? faceCells(face, 1)
                                         : faceCells(face, 0);
        }
      });
  cell_neighbours = CellVector<CellId>(toHost(offsets), toHost(neighbours));
}

const CellVector<CellId> &Topology::getCellNeighbours() {
  if (cell_neighbours.size() == 0)
    buildCellNeighbours();
  return cell_neighbours;
}

ItemValues<CellId> Topology::getCellNeighbour(CellId cellId) {
  return getCellNeighbours()[cellId];
}

void Topology::buildBoundFaceIds() {
  if (face_to_bound_face && bound_face_to_face)
    return;
  // The boundary faces are numbered in the order of the faces
  const DeviceView<CellId **> faceCells = toDevice(face_to_cells.data);
  DeviceView<BoundFaceId **> toBoundary("faceToBoundary", numFaces(), 1);
  size_t amount = 0;
  Kokkos::parallel_scan(
      "Topology::numberBoundaryFaces", numFaces(),
      KOKKOS_LAMBDA(const size_t face, size_t &next, const bool isFinal) {
        const bool isBoundary = faceCells(face, 1) == EmptyItem;
        if (isFinal)
          toBoundary(face, 0) =
              isBoundary ? BoundFaceId{static_cast<ItemIdBaseType>(next)}
                         : BoundFaceId{EmptyItem};
        if (isBoundary)
          next++;
      },
      amount);
  DeviceView<FaceId **> toFace("boundaryToFace", amount, 1);
  Kokkos::parallel_for(
      "Topology::boundaryToFace", numFaces(), KOKKOS_LAMBDA(const size_t face) {
        const size_t boundary = toBoundary(face, 0);
        if (boundary != EmptyItem)
          toFace(boundary, 0) = static_cast<ItemIdBaseType>(face);
      });
  face_to_bound_face =
      std::make_shared<FaceValue<BoundFaceId>>(toHost(toBoundary));
  bound_face_to_face = std::make_shared<BoundFaceValue<FaceId>>(toHost(toFace));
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
