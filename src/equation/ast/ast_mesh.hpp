#pragma once

#include "equation/ast/ast_values.hpp"

class ASTVolume : public ASTAtomic {
public:
  const ASTIndex index;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTVolume (index: " << index << ")";
  };

  ASTVolume(const ASTIndex &index) : index(index) {};

  ASTPtr copy() const override { return std::make_shared<ASTVolume>(index); }

  RPN makeRPN() const override {
    return RPNNode(RPNTypeMeshVolume, RPNData{.indexRef = index.value});
  }
};

inline ASTPtr volume(const ASTIndex &i) {
  return std::make_shared<ASTVolume>(i);
};
