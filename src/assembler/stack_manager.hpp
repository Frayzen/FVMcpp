#pragma once

#include "utils/memory.hpp"

class StackManager {
  DeviceView<double *> stack;
  size_t topIndex;

public:
  KOKKOS_FUNCTION StackManager(const DeviceView<double *> &stack)
      : stack(stack), topIndex(0) {}

  KOKKOS_FUNCTION void push(double value) {
    KOKKOS_ASSERT(topIndex < stack.extent(0));
    stack(topIndex++) = value;
  }
  KOKKOS_FUNCTION double pop() {
    KOKKOS_ASSERT(!empty());
    return stack(--topIndex);
  }
  KOKKOS_FUNCTION bool empty() const { return topIndex == 0; }
};
