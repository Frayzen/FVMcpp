#pragma once
#include "matrix/linsys_mat.hpp"
#include "pch.hpp"

struct RPNNode;
class MatrixView;
class LocalAssembler;

class Mesh;

class FVMAssembler {
private:
  std::vector<RPNNode> rpn_pipeline;
  Mesh &mesh;
  size_t peak_thread_stack_size;

  const int sizeUnknownVec;
  const int Dim;

public:
  FVMAssembler(std::vector<RPNNode> rpn, Mesh &m);

  MatrixView assembleLocalCell(LocalAssembler &context,
                               const std::vector<double> &global_data);

  LinearSystemMatrix assemble(const std::vector<double> &global_data);
};
