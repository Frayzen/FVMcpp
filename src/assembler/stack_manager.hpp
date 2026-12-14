#pragma once

#include <Kokkos_Core.hpp>
class StackManager {
  Kokkos::View<double *> stack;
  size_t topIndex;

public:
  StackManager(Kokkos::View<double *> stack) : stack(stack), topIndex(0) {};

  void push(double value) {
    assert(topIndex < stack.size());
    stack(topIndex++) = value;
  };
  double pop() {
    assert(!empty());
    return stack(--topIndex);
  };
  constexpr bool empty() const { return topIndex == 0; };
};
