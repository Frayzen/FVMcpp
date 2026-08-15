#pragma once

#include <cassert>
#include <cstdint>
#include <functional>
#include <memory>
#include <ostream>
#include <vector>
class AST;
class ASTMatrix;
using ASTPtr = std::shared_ptr<AST>;

enum OpType {
  OpTypeMul,
  OpTypeAdd,
};
ASTPtr applyToEveryCoefficient(ASTMatrix &mat, ASTPtr rhs, OpType opType);

class AST : public std::enable_shared_from_this<AST> {
protected:
  std::vector<ASTPtr> children;

  virtual std::ostream &print(std::ostream &os) const = 0;

  std::ostream &printTree(std::ostream &os,
                          const std::string &prefix = "") const {
    print(os);
    for (size_t i = 0; i < children.size(); ++i) {
      bool isLastChild = (i == children.size() - 1);
      os << "\n" << prefix;
      os << (isLastChild ? "└── " : "├── ");
      std::string extension = prefix + (isLastChild ? "    " : "│   ");
      children[i]->printTree(os, extension);
    }
    return os;
  }

  friend std::ostream &operator<<(std::ostream &os, const AST &ast) {
    return ast.printTree(os);
  }

public:
  virtual ASTPtr leftMultiplyWithMat(ASTMatrix &mat) {
    return applyToEveryCoefficient(mat, this->shared_from_this(), OpTypeMul);
  };
  virtual ASTPtr additionMat(ASTMatrix &mat) {
    return applyToEveryCoefficient(mat, this->shared_from_this(), OpTypeAdd);
  };
  virtual ASTPtr copy() const = 0;
  template <typename ASTType> auto checkType() {
    return dynamic_cast<ASTType *>(this);
  }

  std::vector<ASTPtr> &getChildren() { return children; }
  const std::vector<ASTPtr> &getChildren() const { return children; }

  using Transformer = std::function<ASTPtr(AST &)>;
  ASTPtr transformDfsPostOrder(Transformer &&visit, bool insideMatrices = true);

  using Visitor = std::function<bool(AST &)>;
  void dfsPreOrder(Visitor &&visitor);
};

enum ASTLocation {
  ASTLocationNode,
  ASTLocationCell,
  ASTLocationFace,
};

inline std::ostream &operator<<(std::ostream &os, const ASTLocation &loc) {
  switch (loc) {
  case ASTLocationNode:
    return os << "Node";
  case ASTLocationCell:
    return os << "Cell";
  case ASTLocationFace:
    return os << "Face";
  }
  return os;
}

class ASTIndex : public AST {
public:
  const uint8_t value;
  const ASTLocation type;
  static uint8_t nextIndex;

  ASTIndex(ASTLocation type) : value(nextIndex++), type(type) {}
  ASTIndex(ASTLocation type, uint8_t value) : value(value), type(type) {}

  friend class AST;
  friend class PDE;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTIndex(" << (size_t)value << " at " << type << ")";
  }

  ASTPtr copy() const override {
    return std::make_shared<ASTIndex>(type, value);
  }

  ASTPtr leftMultiplyWithMat(ASTMatrix &) override {
    assert(false && "An ASTIndex cannot be multiplied");
  }

  ASTPtr additionMat(ASTMatrix &) override {
    assert(false && "An ASTIndex cannot be added");
  }
};
inline uint8_t ASTIndex::nextIndex = 0;
