#pragma once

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
  size_t indexRef;
  size_t unknownId;
};

struct RPNDataSumEnd {
  uint8_t createIndex;
  size_t amountChildren;
};

struct RPNDataSumBegin {
  uint8_t sourceIndexRef;
  uint8_t createIndex;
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
