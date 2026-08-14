#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include <algorithm>
#include <cassert>
#include <functional>
#include <iostream>

class PDE {
public:
  ASTIndex index;
  Unknown unknown;
  ASTPtr ast;

  PDE(size_t unknownSize, ASTLocation location,
      std::function<ASTPtr(const Unknown &u, const ASTIndex &index)> generator)
      : index(location), unknown(unknownSize), ast(generator(unknown, index)) {}

  void process() {

    // process
    // 1. invert sum and matrix
    ast = ast->transformDfsPostOrder([](AST &node) {
      if (node.checkType<ASTMultiply>()) {
        auto &kids = node.getChildren();
        auto values = std::stable_partition(
            kids.begin(), kids.end(), [](const ASTPtr &child) {
              return std::dynamic_pointer_cast<ASTSum>(child) != nullptr;
            });
        bool containsSum = values != kids.begin();
        bool containsValues = values != kids.end();
        if (containsSum && containsValues) {
          auto &firstSum = *kids.begin();
          auto &firstSumChildren = firstSum->getChildren();
          assert(firstSumChildren.size() == 1);
          auto multiplyChild =
              std::make_shared<ASTMultiply>(firstSumChildren[0]);
          auto start = values;
          for (; values < kids.end(); values++)
            multiplyChild->getChildren().push_back(*values);
          kids.erase(start, kids.end());
          firstSum->getChildren()[0] = multiplyChild;
          if (kids.size() == 1)
            return firstSum;
        }
      }
      if (node.checkType<ASTPlus>()) {
        auto &kids = node.getChildren();
        std::stable_partition(
            kids.begin(), kids.end(), [](const ASTPtr &child) {
              return std::dynamic_pointer_cast<ASTSum>(child) != nullptr;
            });
      }
      return node.shared_from_this();
    });
    std::cout << "INVERTED SUMS \n" << *ast;

    // 2. merge matrices
    // 3. split by row
  };
};
