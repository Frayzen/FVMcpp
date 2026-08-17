#pragma once

#include <ostream>
enum Location : char {
  LocationNode,
  LocationFace,
  LocationCell,
};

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
