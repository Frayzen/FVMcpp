#include "memory_manager.hpp"

EquationMatrixSet MemoryManager::pushMatSet(const RPNNode &op,
                                            size_t amountCoeffs) {
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, amountCoeffs,
                        itemCounter.itemAmount(op.location)};
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  scratch_ptr += matSet.requiredAllocationSize();
  return matSet;
}

EquationMatrixSet MemoryManager::topMatSet() {
  assert(stack_idx >= 0);
  return stack[stack_idx].getMat(thread_scratchpad);
}
EquationMatrixSet MemoryManager::popMatSet() {
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  stack_idx--;
  return matSet;
}
