#pragma once
#include "local_solver.hpp"
#include "matrix/linsys_mat.hpp"
#include "mesh/mesh.hpp"
#include "rpn_node.hpp"
#include "stack_estimator.hpp"
#include <cassert>
#include <vector>

class FVMSolver {
private:
  std::vector<RPNNode> rpn_pipeline;
  Mesh mesh;
  size_t peak_thread_stack_size;

  const int NumNeighbors;
  const int Dim;

  bool debug;

public:
  FVMSolver(std::vector<RPNNode> rpn, Mesh m)
      : rpn_pipeline(std::move(rpn)), mesh(std::move(m)),
        peak_thread_stack_size(computeMaxTemporaryStorage(rpn_pipeline)),
        NumNeighbors(m.geometry.dimension * 2), Dim(m.geometry.dimension),
        debug(false) {
    peak_thread_stack_size = computeMaxTemporaryStorage(rpn_pipeline);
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
    size_t num_cells = mesh.topology.numCells();
    // Allocation sizing uses maximum bounding tracks safely
    size_t total_allocation_size = peak_thread_stack_size * num_cells *
                                   (NumNeighbors + 2) * (NumNeighbors + 1);
    std::vector<double> device_scratch_buffer(total_allocation_size, 0.0);

    LinearSystemMatrix res(mesh.topology.numFaces() -
                           mesh.topology.numBoundaryFaces());

    for (size_t cell_id = 0; cell_id < num_cells; ++cell_id) {
      LocalSolver context(
          mesh, cell_id, Dim,
          &device_scratch_buffer[cell_id * peak_thread_stack_size *
                                 (NumNeighbors + 2) * (NumNeighbors + 1)],
          debug = (cell_id == 1));
      MatrixView final_view = assembleLocalCell(context, global_data);
      std::cout << "--- Cell [" << cell_id
                << "] Assembled Local Block System ---\n";
      printLocalSystem(final_view);
    }
  }
};
