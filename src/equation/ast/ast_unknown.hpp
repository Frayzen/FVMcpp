#pragma once
#include "ast.hpp"
#include "ast_values.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <cstdint>

class ASTUnknown : public ASTAtomic {
public:
  const ASTIndex index;
  const uint16_t unknownRowId;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTUnknown (index: " << index
              << " | unknownId: " << (size_t)unknownRowId << ")";
  }

  ASTUnknown(const ASTIndex &index, size_t unknownId)
      : index(index), unknownRowId(unknownId) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTUnknown>(index, unknownRowId);
  }

  RPN makeRPN() const override {
    RPNDataUnknown data{
        .indexRef = index.value,
        .unknownRow = unknownRowId,
    };
    return RPNNode(RPNTypeUnknown, RPNData{.dataUnknown = data});
  }
};

class Unknown {
private:
  Unknown(size_t size) : size(size) {}
  friend class MeshArithmetic;

public:
  const size_t size;
  auto operator()(const ASTIndex &index) const {
    auto res = std::make_shared<ASTMatrix>(1, size);
    for (size_t i = 0; i < size; i++)
      res->getChildren().push_back(std::make_shared<ASTUnknown>(index, i));
    return res;
  }

  auto operator()(const ASTIndex &index, size_t unknownId) const {
    return std::make_shared<ASTUnknown>(index, unknownId);
  }
};
