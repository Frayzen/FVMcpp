#include "ast_sum.hpp"
#include "equation/ast/ast_values.hpp"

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

ASTPtr ASTSum::leftMultiplyWithMat(ASTMatrix &left) {
  auto res = children[0]->leftMultiplyWithMat(left);
  auto resMat = res->checkType<ASTMatrix>();
  for (size_t i = 0; i < resMat->height; i++) {
    for (size_t j = 0; j < resMat->width; j++) {
      auto dup = copy();
      dup->getChildren()[0] = (*resMat)(i, j)->copy();
      (*resMat)(i, j) = dup;
    }
  }
  return resMat->shared_from_this();
}

ASTPtr ASTSum::additionMat(ASTMatrix &mat) {
  auto res = children[0]->additionMat(mat);
  auto resMat = res->checkType<ASTMatrix>();
  for (size_t i = 0; i < resMat->height; i++) {
    for (size_t j = 0; j < resMat->width; j++) {
      auto dup = copy();
      dup->getChildren()[0] = (*resMat)(i, j)->copy();
      (*resMat)(i, j) = dup;
    }
  }
  return resMat->shared_from_this();
};
