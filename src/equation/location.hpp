#pragma once

#include "utils/memory.hpp"

#include <ostream>
#include <sstream>
#include <string>
enum Location : char {
  LocationNode,
  LocationFace,
  LocationCell,
  LocationBoundFace,
};

KOKKOS_INLINE_FUNCTION constexpr int combine(Location a, Location b) {
  return (static_cast<int>(a) << 8) | static_cast<int>(b);
}

inline std::ostream &operator<<(std::ostream &os, const Location &loc) {
  switch (loc) {
  case LocationNode:
    return os << "Node";
  case LocationCell:
    return os << "Cell";
  case LocationFace:
    return os << "Face";
  case LocationBoundFace:
    return os << "BoundFace";
  }
  return os;
}

inline std::string toString(const Location &loc) {
  std::ostringstream oss;
  oss << loc;
  return oss.str();
}
