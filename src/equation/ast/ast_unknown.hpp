#pragma once
#include "ast.hpp"
#include "ast_values.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <cstdint>

class ASTUnknown : public ASTAtomic {
public:
  const ASTIndex index;
  const uint16_t unknownId;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTUnknown (index: " << index
              << " | unknownId: " << (size_t)unknownId << ")";
  }

  ASTUnknown(const ASTIndex &index, size_t unknownId)
      : index(index), unknownId(unknownId) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTUnknown>(index, unknownId);
  }

  RPN makeRPN() const override {
    RPNDataUnknown data{
        .indexRef = index.value,
        .unknownId = unknownId,
    };
    return RPNNode(RPNTypeUnknown, RPNData{.dataUnknown = data});
  }
};

class Unknown {
private:
  Unknown(size_t size) : size(size) {}
  friend class PDE;

public:
  const size_t size;
  auto operator()(const ASTIndex &index) const {
    auto res = std::make_shared<ASTMatrix>(1, size);
    auto &children = res->getChildren();
    for (size_t i = 0; i < size; i++)
      children.push_back(std::make_shared<ASTUnknown>(index, i));
    return res;
  }

  auto operator()(const ASTIndex &index, size_t unknownId) const {
    return std::make_shared<ASTUnknown>(index, unknownId);
  }
};
