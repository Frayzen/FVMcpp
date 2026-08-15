#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_values.hpp"

static ASTPtr computeMatrixAddition(ASTMatrix &left, ASTMatrix &right) {
  assert(left.width == right.width && left.height == right.height);
  auto res = std::make_shared<ASTMatrix>(left.width, left.height);
  for (size_t j = 0; j < left.height; j++) {
    for (size_t i = 0; i < right.width; i++) {
      res->getChildren().push_back(left(i, j) + right(i, j));
    }
  }
  return res;
}

ASTPtr computeAddition(AST &left, AST &right) {
  if (!left.checkType<ASTMatrix>() && right.checkType<ASTMatrix>())
    return computeAddition(right, left);
  if (auto lMat = left.checkType<ASTMatrix>()) {
    if (auto rMat = right.checkType<ASTMatrix>())
      return computeMatrixAddition(*lMat, *rMat);
    auto res = std::make_shared<ASTMatrix>(lMat->height, lMat->width);
    for (size_t j = 0; j < lMat->height; j++) {
      for (size_t i = 0; i < lMat->width; i++)
        res->getChildren().push_back((*lMat)(i, j) + right.shared_from_this());
    }
    return res;
  } else {
    return left.shared_from_this() + right.shared_from_this();
  }
}
