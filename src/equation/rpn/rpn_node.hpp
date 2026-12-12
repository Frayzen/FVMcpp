#pragma once

#include "equation/index.hpp"
#include "equation/location.hpp"
#include "equation/node_list.hpp"
#include "utils/memory.hpp"
#include <cassert>
#include <cstdint>

enum RPNType {
#define X(Name, Arity) RPNType##Name,
  NodeList
#undef X
};

inline std::ostream &operator<<(std::ostream &os, RPNType type) {
  switch (type) {
#define X(Name, Arity)                                                         \
  case RPNType##Name:                                                          \
    os << "RPNType" #Name;                                                     \
    break;
    NodeList
#undef X
  };
  return os;
}

inline int arity(RPNType type) {
  switch (type) {
#define X(Name, Arity)                                                         \
  case RPNType##Name:                                                          \
    return Arity;
    NodeList
#undef X
  }
  return -1;
}

struct RPNDataUnknown {
  IndexSlot indexSlot;
  size_t unknownRow;
};

struct RPNDataSumEnd {
  IndexSlot createSlot;
  size_t amountChildren;
};

struct RPNDataSumBegin {
  IndexSlot sourceSlot;
  IndexSlot createSlot;
  Location location;
  // If set, only go through the cell that is across the given face of the
  // source, instead of through all the items connected to it
  bool isAcrossFace;
  IndexSlot faceSlot;
};

struct RPNDataNormal {
  IndexSlot cellSlot;
  IndexSlot otherSlot; // face or node of the cell
  uint8_t component;
};

struct RPNDataDistance {
  IndexSlot cellSlot;
  IndexSlot faceSlot;
};

struct RPNDataPosition {
  IndexSlot indexSlot;
  uint8_t component;
};

struct RPNDataField {
  IndexSlot indexSlot;
  uint32_t fieldId; // in the fields of the RPN
  uint32_t row;
};

union RPNData {
  double scalar;
  uint64_t id;
  RPNDataUnknown dataUnknown;
  RPNDataSumBegin dataSumBegin;
  RPNDataSumEnd dataSumEnd;
  RPNDataNormal dataNormal;
  RPNDataDistance dataDistance;
  RPNDataPosition dataPosition;
  RPNDataField dataField;
  IndexSlot indexSlot;
};

struct RPN;
struct RPNNode {
  RPNData data;
  RPNType type;

  KOKKOS_FUNCTION RPNNode() : type(RPNTypeInvalid) {};
  RPNNode(RPNType type, RPNData data) : data(data), type(type) {}
  RPNNode(RPNType type) : data(), type(type) {}
};
