#include "ast_sum.hpp"
#include "equation/ast/ast_values.hpp"
#include <iostream>

ASTPtr ASTSet::copy() const {
  auto sourceCopy = std::static_pointer_cast<ASTIndex>(sourceIndex.copy());
  auto createdCopy = std::static_pointer_cast<ASTIndex>(createdIndex.copy());
  return std::make_shared<ASTSet>(sourceIndex, createdIndex);
}

ASTPtr ASTSum::copy() const {
  auto setCopy = std::static_pointer_cast<ASTSet>(set->copy());
  auto res = std::make_shared<ASTSum>(setCopy);
  for (auto c : children)
    res->children.push_back(c->copy());
  return res;
}

ASTPtr ASTSum::leftMultiplyWithMat(ASTMatrix &) {
  assert(false && "An ASTSum cannot be multiplied");
}

ASTPtr ASTSum::additionMat(ASTMatrix &) {
  assert(false && "An ASTSum cannot be added");
};
