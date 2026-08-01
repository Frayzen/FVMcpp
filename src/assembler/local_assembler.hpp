#pragma once

#include "matrix/equation_matrix_set.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "pde/rpn_node.hpp"
#include <cassert>

struct StackDescriptor {
  size_t offset;
  size_t rows;
  size_t cols;
  size_t amountCoeffs;
  size_t matrixAmount;
  EquationMatrixSet getMat(double *thread_scratchpad) {
    return EquationMatrixSet(thread_scratchpad + offset, rows, cols,
                             amountCoeffs, matrixAmount);
  }
};

class LocalAssembler {
private:
  size_t dim;
  size_t scratch_ptr;
  StackDescriptor stack[16];
  double *thread_scratchpad;
  Mesh &mesh;
  CellId cellId;

  EquationMatrixSet topMatSet();
  EquationMatrixSet popMatSet();
  EquationMatrixSet pushMatSet(const RPNNode &op, size_t amountCoeffs);
  size_t itemAmount(FVMLocation location);
  size_t coeffAmount(FVMLocation location);
  Coord getItemCoord(FVMLocation location, size_t itemId);

public:
  ssize_t stack_idx;
  bool debug;
  LocalAssembler(Mesh &m, CellId cellId, int dim, double *thread_scratchpad)
      : dim(dim), scratch_ptr(0), stack(), thread_scratchpad(thread_scratchpad),
        mesh(m), cellId(cellId), stack_idx(-1), debug(false) {}

  void handleFunction(const RPNNode &op);
  void handleUnkown(const RPNNode &op);

  void handleSpaceVar(const RPNNode &op);

  void handleConstantOrMatrix(const RPNNode &op,
                              const std::vector<double> &global_data);

  void handleGrad(const RPNNode &op);

  void handleDiv(const RPNNode &op);

  void handleBinaryOperation(const RPNNode &op);

  void apply(const RPNNode &op, const EquationMatrixSet &left,
             const EquationMatrixSet &right, EquationMatrixSet &res);

  EquationMatrixSet getFinalView();
};

void dbg();
