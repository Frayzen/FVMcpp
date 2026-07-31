#pragma once
#include "assembler/stack_estimator.hpp"
#include "local_assembler.hpp"
#include "matrix/linsys_mat.hpp"
#include "mesh/mesh.hpp"
#include "pde/rpn_node.hpp"
#include <cassert>
#include <vector>

class FVMAssembler {
private:
  std::vector<RPNNode> rpn_pipeline;
  Mesh mesh;
  size_t peak_thread_stack_size;

  const size_t sizeUnknownVec;
  const size_t dim;

public:
  FVMAssembler(std::vector<RPNNode> rpn, Mesh m)
      : rpn_pipeline(std::move(rpn)), mesh(std::move(m)),
        peak_thread_stack_size(computeMaxTemporaryStorage(rpn_pipeline)),
        sizeUnknownVec(getUnkownSize(rpn_pipeline)), dim(m.geometry.dimension) {
  }

  EquationMatrixSet assembleLocalCell(LocalAssembler &context,
                                      const std::vector<double> &global_data);

  LinearSystemMatrix assemble(const std::vector<double> &global_data);
};
