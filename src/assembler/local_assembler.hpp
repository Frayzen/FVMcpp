#pragma once

#include "assembler/memory_manager.hpp"
#include "matrix/equation_matrix_set.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "pde/rpn_node.hpp"
#include <cassert>

class LocalAssembler {
private:
  Mesh &mesh;
  MemoryManager memoryManager;
  LocalItemCounter itemCounter;
  size_t dimension = mesh.dimension();
  CellId cellId;

public:
  bool debug;
  LocalAssembler(Mesh &m, CellId cellId, double *thread_scratchpad,
                 FVMLocation location)
      : mesh(m), memoryManager(itemCounter, thread_scratchpad),
        itemCounter(mesh, location, cellId), cellId(cellId), debug(false) {
    itemCounter.precompute(true, true, true);
  }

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
