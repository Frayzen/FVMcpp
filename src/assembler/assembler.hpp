#pragma once
#include "assembler/stack_estimator.hpp"
#include "local_assembler.hpp"
#include "matrix/linsys_mat.hpp"
#include "mesh/mesh.hpp"
#include "rpn_node.hpp"
#include <cassert>
#include <vector>

class FVMSolver {
private:
  std::vector<RPNNode> rpn_pipeline;
  Mesh mesh;
  size_t peak_thread_stack_size;

  const int sizeUnknownVec;
  const int Dim;

public:
  FVMSolver(std::vector<RPNNode> rpn, Mesh m)
      : rpn_pipeline(std::move(rpn)), mesh(std::move(m)),
        peak_thread_stack_size(computeMaxTemporaryStorage(rpn_pipeline)),
        sizeUnknownVec(getUnkownSize(rpn_pipeline)), Dim(m.geometry.dimension) {
  }

  MatrixView assembleLocalCell(LocalSolver &context,
                               const std::vector<double> &global_data) {
    for (size_t i = 0; i < rpn_pipeline.size(); ++i) {
      const RPNNode &op = rpn_pipeline[i];

      if (op.type == OpType::Variable)
        context.handleVariable(op);
      else if (op.type == OpType::Constant || op.type == OpType::Matrix) {
        context.handleConstantOrMatrix(op, global_data);
      } else if (op.type == OpType::Grad) {
        context.handleGrad(op);
      } else if (op.type == OpType::Div) {
        context.handleDiv(op);
      } else {
        context.handleBinaryOperation(op);
      }
    }
    return context.getFinalView();
  }

  void assemble(const std::vector<double> &global_data) {
    auto &topo = mesh.topology;
    size_t num_cells = topo.numCells();

    size_t NumNeighbors = Dim * 2; // TODO adapt thht
    size_t total_allocation_size = peak_thread_stack_size * num_cells *
                                   (NumNeighbors + 2) * (NumNeighbors + 1);
    std::vector<double> device_scratch_buffer(total_allocation_size, 0.0);
    size_t sizePerUnkown =
        2 * (topo.numFaces() - topo.numBoundaryFaces()) + topo.numCells();

    LinearSystemMatrix res(sizePerUnkown * sizeUnknownVec);

    size_t cur = 0;
    for (CellId cellId : topo.cells()) {
      LocalSolver context(
          mesh, cellId, Dim,
          &device_scratch_buffer[cellId * peak_thread_stack_size *
                                 (NumNeighbors + 2) * (NumNeighbors + 1)]);
      MatrixView final_view = assembleLocalCell(context, global_data);
      std::cout << "--- Cell [" << cellId
                << "] Assembled Local Block System ---\n";
      printLocalSystem(final_view);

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
        // TODO handle source vector.
        // set at row of vector f value equation.constant()
      }
    }
    assert(cur == sizePerUnkown * sizeUnknownVec);
  }
};
