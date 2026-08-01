#pragma once

#include "assembler/local_item_counter.hpp"
#include "matrix/equation_matrix_set.hpp"
#include "pde/rpn_node.hpp"
class MemoryManager {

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

private:
  size_t scratch_ptr;
  StackDescriptor stack[16];
  double *thread_scratchpad;
  ssize_t stack_idx;
  LocalItemCounter &itemCounter;

public:
  EquationMatrixSet topMatSet();
  EquationMatrixSet popMatSet();
  EquationMatrixSet pushMatSet(const RPNNode &op, size_t amountCoeffs);
  MemoryManager(LocalItemCounter &itemCounter, double *thread_scratchpad)
      : scratch_ptr(0), thread_scratchpad(thread_scratchpad), stack_idx(-1),
        itemCounter(itemCounter) {}
};
