#pragma once
#include "utils/memory.hpp"
#include <cstdint>
class Dimension {
private:
  enum Value : uint8_t {
    d_one = 1,
    d_two = 2,
    d_three = 3,
  };
  Value val;

public:
  KOKKOS_FUNCTION Dimension(int v) : val(static_cast<Value>(v)) {}

  KOKKOS_FUNCTION operator uint8_t() const { return val; }

  // Only on the host
  static const Dimension one;
  static const Dimension two;
  static const Dimension three;
};
