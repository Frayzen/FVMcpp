#pragma once

#include "equation/location.hpp"
#include <cassert>
#include <cstdint>
enum RPNType {
  RPNTypeScalar,
  RPNTypeMul,
  RPNTypePlus,
  RPNTypeSum,
  RPNTypeUnknown,
};
inline int arity(RPNType type) {
  switch (type) {
  case RPNTypeMul:
  case RPNTypePlus:
    return 2;
  case RPNTypeSum:
    return 1;
  case RPNTypeUnknown:
  case RPNTypeScalar:
    return 0;
  }
  assert(false && "Unhandle RPN");
  return -1;
}

struct RPNDataUnknown {
  size_t indexRef;
  size_t unknownId;
};

struct RPNDataSum {
  size_t indexRef;
  Location location;
};
union RPNData {
  double scalar;
  uint64_t id;
  RPNDataUnknown dataUnknown;
  RPNDataSum dataSum;
};

struct RPN;
struct RPNNode {
  const RPNData data;
  const RPNType type;

  RPNNode() = delete;
  RPNNode(RPNType type, RPNData data) : data(data), type(type) {}
  RPNNode(RPNType type) : data(), type(type) {}
};
