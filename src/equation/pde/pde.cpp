#include "pde.hpp"
#include "equation/ast/ast_sum.hpp"
#include <algorithm>
#include <iostream>

// sort the children like:
//  [ SUMS, MATRICES, REST ]
// and return the iterator to the first MATRICES element
static auto sortChildren(AST &node) {
  auto &kids = node.getChildren();
  auto firstNonSum =
      std::stable_partition(kids.begin(), kids.end(), [](const ASTPtr &child) {
        return std::dynamic_pointer_cast<ASTSum>(child) != nullptr;
      });
  auto firstNonMat =
      std::stable_partition(firstNonSum, kids.end(), [](const ASTPtr &child) {
        return std::dynamic_pointer_cast<ASTMatrix>(child) != nullptr;
      });
  std::stable_partition(firstNonMat, kids.end(), [](const ASTPtr &child) {
    return std::dynamic_pointer_cast<ASTScalar>(child) != nullptr;
  });
  return firstNonSum;
}

ASTPtr applyOperation(ASTPtr &lhs, ASTPtr &rhs, OpType opType) {
  if (opType == OpTypeMul) {
    if (auto mat = lhs->checkType<ASTMatrix>())
      return rhs->leftMultiplyWithMat(*mat);
    else
      return lhs * rhs;
  }
  if (opType == OpTypeAdd) {
    if (auto mat = lhs->checkType<ASTMatrix>())
      return rhs->additionMat(*mat);
    else if (auto mat = rhs->checkType<ASTMatrix>())
      return lhs->additionMat(*mat);
    else
      return lhs + rhs;
  }
  assert(false && "Something wrong happened...");
}

using iterator = std::vector<ASTPtr>::iterator;
ASTPtr reduce(iterator begin, iterator end, OpType opType) {
  assert(begin != end && "reduce called on empty range");
  double identity;
  if (opType == OpTypeAdd)
    identity = 0;
  else if (opType == OpTypeMul)
    identity = 1;
  else
    assert(false && "Wrong op type");
  ASTPtr acc = std::make_shared<ASTScalar>(identity);
  for (auto it = begin; it != end; ++it)
    acc = applyOperation(acc, *it, opType);
  return acc;
}

ASTPtr distributeSum(ASTSum &sum) {
  auto res = sum.getChildren()[0]->copy();
  auto emptySum = sum.copy();
  emptySum->getChildren().clear();
  if (auto resMat = res->checkType<ASTMatrix>()) {
    assert(resMat);
    for (size_t i = 0; i < resMat->height; i++) {
      for (size_t j = 0; j < resMat->width; j++) {
        auto dup = emptySum->copy();
        dup->getChildren().push_back((*resMat)(i, j)->copy());
        (*resMat)(i, j) = dup;
      }
    }
    return resMat->shared_from_this();
  }
  return sum.shared_from_this();
}

void PDE::process() {
  std::cout << "INPUT\n" << *ast << "\n";
  ast = ast->transformDfsPostOrder(
      [](AST &node) {
        if (node.checkType<ASTMultiply>()) {
          // std::cout << "MUL \n" << node << std::endl;
          auto firstMat = sortChildren(node);
          auto &children = node.getChildren();
          auto res = reduce(firstMat, children.end(), OpTypeMul);
          bool containsSum = firstMat != children.begin();
          if (containsSum) {
            children.erase(firstMat, children.end());
            auto firstSum = children[0];
            assert(firstSum->getChildren().size() == 1);
            auto &sumContent = firstSum->getChildren()[0];
            sumContent = applyOperation(sumContent, res, OpType::OpTypeMul);
            res = (children.size() == 1) ? firstSum : node.shared_from_this();
          }
          // std::cout << "RES \n" << *res << std::endl;
          return res;
        }
        if (node.checkType<ASTPlus>()) {
          // std::cout << "PLUS \n" << node << std::endl;
          sortChildren(node);
          auto &children = node.getChildren();
          auto res = reduce(children.begin(), children.end(), OpTypeAdd);
          // std::cout << "RES \n" << *res << std::endl;
          return res;
        }
        if (auto sum = node.checkType<ASTSum>()) {
          // std::cout << "DISTRIBUTE SUM \n" << node << std::endl;
          auto res = distributeSum(*sum);
          // std::cout << "RES \n" << *res << std::endl;
          return res;
        }
        return node.shared_from_this();
      },
      false);
  // std::cout << "REDUCE\n" << *ast << "\n";
  auto mat = ast->checkType<ASTMatrix>();
  assert(mat);
  assert(mat->height == unknown.size && mat->width == 1);

  auto equations = ast->getChildren();
  for (auto &c : equations) {
    std::cout << "CHECK\n" << *c << "\n";
    c->dfsPreOrder([](AST &node) {
      assert(!node.checkType<ASTMatrix>());
      return true;
    });
    std::cout << "TO RPN\n" << c->makeRPN() << "\n";
  }
};
