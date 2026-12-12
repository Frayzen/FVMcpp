#include "mesh/topology/topology_builder.hpp"
#include "mesh/device_mesh.hpp"

Topology TopologyBuilder::build() {
  Topology res(nbNodes);
  res.cell_to_faces = cell_to_faces.build();
  res.face_to_nodes = face_to_nodes.build();

  // Several cells write on the same face at the same time, hence the atomic
  // operations. The first cell of a face is the one with the lowest id.
  const DeviceLists<FaceId> cellFaces = res.cell_to_faces;
  DeviceView<ItemIdBaseType *> lowest("lowestCell", numFaces());
  DeviceView<ItemIdBaseType *> highest("highestCell", numFaces());
  DeviceView<int *> amount("amountFaceCells", numFaces());
  Kokkos::deep_copy(lowest, EmptyItem);
  Kokkos::parallel_for(
      "TopologyBuilder::gatherCells", numCells(),
      KOKKOS_LAMBDA(const size_t cell) {
        const auto id = static_cast<ItemIdBaseType>(cell);
        for (size_t i = cellFaces.begin(cell); i < cellFaces.end(cell); i++) {
          const size_t face = cellFaces.id(i);
          Kokkos::atomic_min(&lowest(face), id);
          Kokkos::atomic_max(&highest(face), id);
          Kokkos::atomic_inc(&amount(face));
        }
      });
  DeviceView<CellId **> faceCells("faceCells", numFaces(), 2);
  Kokkos::parallel_for(
      "TopologyBuilder::faceCells", numFaces(),
      KOKKOS_LAMBDA(const size_t face) {
        KOKKOS_ASSERT(amount(face) <= 2);
        faceCells(face, 0) = lowest(face);
        faceCells(face, 1) =
            amount(face) == 2 ? CellId{highest(face)} : CellId{EmptyItem};
      });
  res.face_to_cells = FaceArray<CellId>(toHost(faceCells));
  return res;
}
