#pragma once

#include "equation/rpn/rpn.hpp"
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
  virtual RPN makeRPN() const = 0;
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
