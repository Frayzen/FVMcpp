#pragma once

#include "assembler/index.hpp"
#include "equation/location.hpp"
#include <cassert>
#include <cstdint>

enum RPNType {
  RPNTypeInvalid,
  RpnTypeNewRow,
  RPNTypeScalar,
  RPNTypeMul,
  RPNTypeContribute,
  RPNTypePlus,
  RPNTypeSumBegin,
  RPNTypeSumEnd,
  RPNTypeUnknown,
  RpnTypeSin,
  RpnTypeCos,
};

inline std::ostream &operator<<(std::ostream &os, RPNType type) {
  switch (type) {
  case RpnTypeNewRow:
    os << "RpnTypeNewRow";
    break;
  case RPNTypeScalar:
    os << "RPNTypeScalar";
    break;
  case RPNTypeContribute:
    os << "RPNTypeContribute";
    break;
  case RPNTypePlus:
    os << "RPNTypePlus";
    break;
  case RPNTypeMul:
    os << "RPNTypeMul";
    break;
  case RPNTypeSumBegin:
    os << "RPNTypeSumBegin";
    break;
  case RPNTypeSumEnd:
    os << "RPNTypeSumEnd";
    break;
  case RPNTypeUnknown:
    os << "RPNTypeUnknown";
    break;
  case RpnTypeSin:
    os << "RpnTypeSin";
    break;
  case RpnTypeCos:
    os << "RpnTypeCos";
    break;
  default:
    assert(false && "Unhandle RPN");
  };
  return os;
}

inline int arity(RPNType type) {
  switch (type) {
  case RPNTypeMul:
  case RPNTypePlus:
  case RPNTypeSumEnd:
    return 2;
  case RpnTypeSin:
  case RpnTypeCos:
  case RPNTypeContribute:
    return 1;
  case RPNTypeUnknown:
  case RPNTypeScalar:
  case RPNTypeSumBegin:
    return 0;
  case RPNTypeInvalid:
  case RpnTypeNewRow:
    assert(false && "Unhandle RPN");
    break;
  }
  return -1;
}

struct RPNDataUnknown {
  IndexRef indexRef;
  size_t unknownRow;
};

struct RPNDataSumEnd {
  IndexRef createIndex;
  size_t amountChildren;
};

struct RPNDataSumBegin {
  IndexRef sourceIndexRef;
  IndexRef createIndex;
  Location location;
};
union RPNData {
  double scalar;
  uint64_t id;
  RPNDataUnknown dataUnknown;
  RPNDataSumBegin dataSumBegin;
  RPNDataSumEnd dataSumEnd;
};

struct RPN;
struct RPNNode {
  RPNData data;
  RPNType type;

  RPNNode() : type(RPNTypeInvalid) {};
  RPNNode(RPNType type, RPNData data) : data(data), type(type) {}
  RPNNode(RPNType type) : data(), type(type) {}
};
