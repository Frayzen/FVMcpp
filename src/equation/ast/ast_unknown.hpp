#pragma once
#include "ast.hpp"
#include "ast_values.hpp"

class ASTUnknown : public ASTValue {
public:
  const ASTIndex index;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTUnknown (size: " << height << " | id: " << index << ")";
  }

  ASTUnknown(const ASTIndex &index, size_t size)
      : ASTValue(1, size), index(index) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTUnknown>(index, height);
  }
};

class Unknown {
private:
  Unknown(size_t size) : size(size) {}
  friend class PDE;

public:
  const size_t size;
  auto operator()(const ASTIndex &index) const {
    return std::make_shared<ASTUnknown>(ASTUnknown(index, size));
  }
};
