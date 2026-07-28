#pragma once

#include "matrix/matrix_view.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "pch.hpp"
#include "pde/rpn_node.hpp"

class Mesh;

struct StackDescriptor {
  int offset;
  int rows;
  int cols;
  FVMLocation location;
};

class LocalAssembler {
  int numFaces;
  int Dim;
  int scratch_ptr;
  StackDescriptor stack[16];
  int stack_idx;
  double *thread_scratchpad;
  Mesh &mesh;
  CellId cellId;

public:
  bool debug;
  LocalAssembler(Mesh &m, CellId cellId, int dim, double *thread_scratchpad);

  void handleFunction(const RPNNode &op);
  void handleUnkown(const RPNNode &op);

  void handleSpaceVar(const RPNNode &op);

  void handleConstantOrMatrix(const RPNNode &op,
                              const std::vector<double> &global_data);

  void handleGrad(const RPNNode &op);

  void handleDiv(const RPNNode &op);

  void handleBinaryOperation(const RPNNode &op);

  void apply(const RPNNode &op, const MatrixView &left, const MatrixView &right,
             MatrixView &res);

  MatrixView getFinalView();
};
