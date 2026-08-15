#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_values.hpp"

ASTPtr computeDistribution(ASTSum &sum) {
  assert(sum.getChildren().size() == 1);
  auto target = sum.getChildren()[0];
  sum.getChildren().clear();
  if (auto mat = target->checkType<ASTMatrix>()) {
    auto res = std::make_shared<ASTMatrix>(mat->height, mat->width);
    for (size_t j = 0; j < mat->height; j++) {
      for (size_t i = 0; i < mat->width; i++) {
        auto node = sum.copy();
        node->getChildren().push_back((*mat)(i, j)->copy());
        res->getChildren().push_back(node);
      }
    }
    return res;
  }
  return sum.shared_from_this();
}
