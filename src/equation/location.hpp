#pragma once

#include <ostream>
enum Location : char {
  LocationNode,
  LocationFace,
  LocationCell,
};

constexpr inline int combine(Location a, Location b) {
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
  }
  return os;
}
