#include "assembler.hpp"
#include "assembler/local_assembler.hpp"
#include "assembler/stack_estimator.hpp"
#include "mesh/geometry.hpp"
#include "mesh/mesh.hpp"
#include "mesh/topology/topology.hpp"

FVMAssembler::FVMAssembler(std::vector<RPNNode> rpn, Mesh &m)
    : rpn_pipeline(std::move(rpn)), mesh(m),
      peak_thread_stack_size(computeMaxTemporaryStorage(rpn_pipeline)),
      sizeUnknownVec(getUnkownSize(rpn_pipeline)),
      Dim(m.getGeometry().dimension) {}

MatrixView
FVMAssembler::assembleLocalCell(LocalAssembler &context,
                                const std::vector<double> &global_data) {

  for (size_t i = 0; i < rpn_pipeline.size(); ++i) {
    const RPNNode &op = rpn_pipeline[i];

    switch (op.type) {
    case OpType::Unknown:
      context.handleUnkown(op);
      break;
    case OpType::Constant:
    case OpType::Matrix:
      context.handleConstantOrMatrix(op, global_data);
      break;
    case OpType::Grad:
      context.handleGrad(op);
      break;
    case OpType::Div:
      context.handleDiv(op);
      break;
    case OpType::SpaceVector:
    case OpType::SpaceVarX:
    case OpType::SpaceVarY:
    case OpType::SpaceVarZ:
      context.handleSpaceVar(op);
      break;
#define X(Name, _) case OpType::Name:
      FunctionList
#undef X
          context.handleFunction(op);
      break;
    default:
      context.handleBinaryOperation(op);
      break;
    }
  }
  return context.getFinalView();
}

LinearSystemMatrix
FVMAssembler::assemble(const std::vector<double> &global_data) {
  auto &topo = mesh.getTopology();
  size_t num_cells = topo.numCells();

  size_t total_allocation_size =
      peak_thread_stack_size * num_cells *
      20; // TODO optimize this 20 (down there as well)
  std::vector<double> device_scratch_buffer(total_allocation_size, 0.0);
  size_t sizePerUnkown =
      2 * (topo.numFaces() - topo.numBoundaryFaces()) + topo.numCells();

  LinearSystemMatrix res(sizePerUnkown * sizeUnknownVec,
                         topo.numCells() * sizeUnknownVec, sizeUnknownVec);

  size_t cur = 0;
  for (CellId cellId : topo.cells()) {
    LocalAssembler local_assembler(
        mesh, cellId, Dim,
        &device_scratch_buffer[cellId * peak_thread_stack_size * 20]);
    // local_assembler.debug = cellId == 44;
    MatrixView final_view = assembleLocalCell(local_assembler, global_data);
    // std::cout << "--- Cell [" << cellId
    //           << "] Assembled Local Block System ---\n";
    // std::cout << final_view;

    auto faces = topo.getCellFaces(cellId);
    auto nbNeighbour = faces.size;

    assert(final_view.getCols() == 1);
    assert(final_view.getEquationsPerMatrix() == 1); // assert cell centered
    assert(final_view.getNumNeighbors() == nbNeighbour);

    for (int i = 0; i < sizeUnknownVec; i++) {
      auto equation = final_view.cellEquations(i, 0).getEquation(0);

      size_t row = cellId * sizeUnknownVec + i;
      res.set(cur++, equation.self(), row, row);
      for (size_t nId = 0; nId < nbNeighbour; nId++) {
        if (!topo.isBoundaryFace(faces[nId])) {
          CellId neighCellId = topo.getCellNeighbour(cellId, nId);
          auto nCoeff = neighCellId * sizeUnknownVec + i;
          res.set(cur++, equation.neighbor(nId), row, nCoeff);
        }
      }
      res.setKnown(row, -equation.constant());
    }
  }
  assert(cur == sizePerUnkown * sizeUnknownVec);
  return res;
}
