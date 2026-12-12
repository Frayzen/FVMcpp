#pragma once

#include "assembler/index.hpp"
#include "equation/location.hpp"
#include "equation/node_list.hpp"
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
  IndexRef indexRef;
};

struct RPN;
struct RPNNode {
  RPNData data;
  RPNType type;

  RPNNode() : type(RPNTypeInvalid) {};
  RPNNode(RPNType type, RPNData data) : data(data), type(type) {}
  RPNNode(RPNType type) : data(), type(type) {}
};
