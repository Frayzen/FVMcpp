#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include "equation/pde/additioner.hpp"
#include "equation/pde/distributer.hpp"
#include "equation/pde/multiplier.hpp"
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
    std::cout << "INVERTED SUMS \n" << *ast << "\n";

    // 2. merge matrices
    ast = ast->transformDfsPostOrder([](AST &node) {
      if (node.checkType<ASTMultiply>()) {
        auto &children = node.getChildren();
        auto firstMat = std::find_if(
            children.begin(), children.end(), [](const ASTPtr &ptr) {
              return !std::dynamic_pointer_cast<ASTSum>(ptr);
            });
        while (firstMat != children.end() &&
               std::next(firstMat) != children.end()) {
          auto second = std::next(firstMat);
          auto product = computeMultiplication(**firstMat, **second);
          *firstMat = product;
          children.erase(second);
        }
        if (children.size() == 1)
          return children[0];
      }

      if (node.checkType<ASTPlus>()) {
        auto &children = node.getChildren();
        auto firstMat = std::find_if(
            children.begin(), children.end(), [](const ASTPtr &ptr) {
              return !std::dynamic_pointer_cast<ASTSum>(ptr);
            });
        while (firstMat != children.end() &&
               std::next(firstMat) != children.end()) {
          auto second = std::next(firstMat);
          auto addition = computeAddition(**firstMat, **second);
          *firstMat = addition;
          children.erase(second);
          ++firstMat;
        }
        if (children.size() == 1)
          return children[0];
      }

      return node.shared_from_this();
    });
    std::cout << "MERGE MATRICES\n" << *ast << "\n";

    // 3. insert sums
    ast = ast->transformDfsPostOrder([](AST &node) {
      if (auto sum = node.checkType<ASTSum>()) {
        return computeDistribution(*sum);
      }
      return node.shared_from_this();
    });
    std::cout << "INSERT SUMS \n" << *ast << "\n";

    // 4. add up matrices
    ast = ast->transformDfsPostOrder([](AST &node) {
      if (node.checkType<ASTPlus>()) {
        auto &children = node.getChildren();
        auto firstMat = std::find_if(
            children.begin(), children.end(), [](const ASTPtr &ptr) {
              return !std::dynamic_pointer_cast<ASTSum>(ptr);
            });
        while (firstMat != children.end() &&
               std::next(firstMat) != children.end()) {
          auto second = std::next(firstMat);
          auto addition = computeAddition(**firstMat, **second);
          *firstMat = addition;
          children.erase(second);
          ++firstMat;
        }
        if (children.size() == 1)
          return children[0];
      }

      return node.shared_from_this();
    });
    std::cout << "ADD UP MATRICES \n" << *ast << "\n";

    auto mat = ast->checkType<ASTMatrix>();
    assert(mat);
    assert(mat->height == unknown.size && mat->width == 1);
  };
};
