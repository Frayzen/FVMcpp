#include "ast_sum.hpp"

ASTPtr ASTSet::copy() const {
  return std::make_shared<ASTSet>(sourceIndex, createdIndex, faceIndex);
}

ASTPtr ASTSum::copy() const {
  auto setCopy = std::static_pointer_cast<ASTSet>(set->copy());
  auto res = std::make_shared<ASTSum>(setCopy);
  for (auto c : children)
    res->children.push_back(c->copy());
  return res;
}
