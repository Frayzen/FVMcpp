#pragma once
#include <iostream>
#include <string>

#include <iostream>
#include <string>

enum class OpType {
  Unknown,
  Constant,
  Matrix,
  Add,
  Sub,
  SpaceVarX,
  SpaceVarY,
  SpaceVarZ,
  Multiply,
  Grad,
  Div,
  Dot
};

enum class FVMLocation { CellCenter, FaceCenter, Unknown };

// Flat RPN descriptor modified with explicit matrix bounds
struct RPNNode {
  OpType type;
  int rows;
  int cols;
  FVMLocation location;
  size_t data_index;
  size_t data_size;
};

inline std::string opToString(OpType type) {
  switch (type) {
  case OpType::Unknown:
    return "Unknown (u)";
  case OpType::Constant:
    return "Constant Scalar";
  case OpType::Matrix:
    return "Matrix Constant";
  case OpType::Add:
    return "Addition (+)";
  case OpType::Sub:
    return "Subtraction (-)";
  case OpType::Multiply:
    return "Multiplication (*)";
  case OpType::Grad:
    return "Gradient (grad)";
  case OpType::Div:
    return "Divergence (div)";
  case OpType::Dot:
    return "Dot Product (dot)";
  case OpType::SpaceVarX:
    return "X var (x)";
  case OpType::SpaceVarY:
    return "Y var (y)";
  case OpType::SpaceVarZ:
    return "Z var (z)";
  }
  return "Unknown";
}

// utils to print

inline std::ostream &operator<<(std::ostream &os, OpType type) {
  os << opToString(type);
  return os;
}

inline std::ostream &operator<<(std::ostream &os, FVMLocation loc) {
  switch (loc) {
  case FVMLocation::CellCenter:
    os << "CellCenter";
    break;
  case FVMLocation::FaceCenter:
    os << "FaceCenter";
    break;
  case FVMLocation::Unknown:
    os << "Unknown";
    break;
  }
  return os;
}

inline std::ostream &operator<<(std::ostream &os, const RPNNode &node) {
  os << "RPNNode: Type=" << node.type << ", Rows=" << node.rows
     << ", Cols=" << node.cols << ", Location="
     << ((node.location == FVMLocation::CellCenter)   ? "CellCenter"
         : (node.location == FVMLocation::FaceCenter) ? "FaceCenter"
                                                      : "Unknown")
     << ", DataIndex=" << node.data_index << ", DataSize=" << node.data_size;
  return os;
}
