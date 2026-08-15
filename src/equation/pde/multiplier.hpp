#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_values.hpp"

static ASTPtr computeMatrixMultiplication(ASTMatrix &left, ASTMatrix &right) {
  assert(left.width == right.height);
  auto res = std::make_shared<ASTMatrix>(right.width, left.height);
  for (size_t j = 0; j < left.height; j++) {
    for (size_t i = 0; i < right.width; i++) {
      ASTPtr val = left(j, 0) * right(0, i);
      for (size_t k = 1; k < left.width; k++) {
        val = val + left(j, k) * right(k, i);
      }
      res->getChildren().push_back(val);
    }
  }
  return res;
}

ASTPtr computeMultiplication(AST &left, AST &right) {
  if (!left.checkType<ASTMatrix>() && right.checkType<ASTMatrix>())
    return computeMultiplication(right, left);
  if (auto lMat = left.checkType<ASTMatrix>()) {
    if (auto rMat = right.checkType<ASTMatrix>())
      return computeMatrixMultiplication(*lMat, *rMat);
    auto res = std::make_shared<ASTMatrix>(lMat->width, lMat->height);
    for (size_t j = 0; j < lMat->height; j++) {
      for (size_t i = 0; i < lMat->width; i++)
        res->getChildren().push_back((*lMat)(i, j) * right.shared_from_this());
    }
    return res;
  } else {
    return left.shared_from_this() * right.shared_from_this();
  }
}
