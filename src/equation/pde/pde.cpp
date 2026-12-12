#include "pde.hpp"
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/rpn/rpn.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <algorithm>
#include <iostream>

// sort the children like:
//  [ SUMS, MATRICES, REST ]
// and return the iterator to the first MATRICES element
static void sortChildren(AST &node) {
  auto &kids = node.getChildren();
  std::stable_partition(kids.begin(), kids.end(), [](const ASTPtr &child) {
    return std::dynamic_pointer_cast<ASTMatrix>(child) != nullptr;
  });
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

ASTPtr distributeFunction(ASTFunction &sum) {
  assert(sum.getChildren().size() == 1);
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

ASTPtr expandMulAndSum(ASTPtr eq) {
  return eq->transformDfsPostOrder([](AST &node) {
    assert(!node.checkType<ASTMatrix>());
    if (auto mul = node.checkType<ASTMultiply>()) {
      auto children = mul->getChildren();
      auto createdPlus = std::make_shared<ASTPlus>();
      auto &createdPlusChildren = createdPlus->getChildren();
      createdPlusChildren.push_back(std::make_shared<ASTMultiply>());
      for (auto child : children) {
        if (child->checkType<ASTPlus>()) {
          std::vector<ASTPtr> res;
          for (auto plusChild : child->getChildren()) {
            for (auto alreadyProcessedChild : createdPlusChildren) {
              ASTPtr copy = alreadyProcessedChild->copy();
              copy = copy * plusChild;
              res.push_back(copy);
            }
          }
          createdPlusChildren = res;
        } else {
          for (ASTPtr &topC : createdPlusChildren)
            topC = topC * child;
        }
      }
      if (createdPlusChildren.size() == 1)
        return createdPlusChildren[0];
      return createdPlus->shared_from_this();
    }
    if (auto sum = node.checkType<ASTSum>()) {
      auto &child = sum->getChildren()[0];
      if (child->checkType<ASTPlus>()) {
        sum->getChildren().clear();
        auto build = scalar(0);
        for (auto c : child->getChildren()) {
          auto sumTmp = sum->copy();
          sumTmp->getChildren().push_back(c);
          build->getChildren().push_back(sumTmp);
        }
        return build->shared_from_this();
      }
    }
    if (node.checkType<ASTPlus>()) {
      // std::cout << "PLUS \n" << node << std::endl;
      sortChildren(node);
      auto &children = node.getChildren();
      auto res = reduce(children.begin(), children.end(), OpTypeAdd);
      // std::cout << "RES \n" << *res << std::endl;
      return res;
    }
    return node.shared_from_this();
  });
}

static bool assertLinearInUnknowns(const ASTPtr &node, Location rootLocation) {
  std::vector<bool> childHasUnknown;
  childHasUnknown.reserve(node->getChildren().size());
  for (auto &c : node->getChildren())
    childHasUnknown.push_back(assertLinearInUnknowns(c, rootLocation));

  bool hasUnknown = false;
  if (auto unknown = node->checkType<ASTUnknown>()) {
    hasUnknown = true;
    assert(unknown->index.location == rootLocation &&
           "Unsupported unknown not on root location");
  }
  for (bool b : childHasUnknown)
    hasUnknown = hasUnknown || b;

  if (node->checkType<ASTMultiply>()) {
    int unknownBranches = 0;
    for (bool b : childHasUnknown)
      unknownBranches += b ? 1 : 0;
    assert(unknownBranches <= 1 &&
           "Nonlinear term: two unknowns multiplied together");
  }

  return hasUnknown;
}

void MeshArithmetic::astOfVectorToVectorOfAst() {
  ast = ast->transformDfsPostOrder(
      [](AST &node) {
        if (node.checkType<ASTMultiply>()) {
          // std::cout << "MUL \n" << node << std::endl;
          sortChildren(node);
          auto &children = node.getChildren();
          auto res = reduce(children.begin(), children.end(), OpTypeMul);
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
        if (auto sum = node.checkType<ASTFunction>()) {
          // std::cout << "DISTRIBUTE FUNCTION \n" << node << std::endl;
          auto res = distributeFunction(*sum);
          // std::cout << "RES \n" << *res << std::endl;
          return res;
        }
        return node.shared_from_this();
      },
      false);
  if (auto scalar = ast->checkType<ASTScalar>())
    ast = matrix({{scalar->scalar}});
}

RPN MeshArithmetic::equationToRPN(ASTPtr &equation) {
  // std::cout << "CHECK\n" << *c << "\n";
  ASTPtr res = expandMulAndSum(equation);
  // std::cout << "EXPAND MUL AND SUM\n" << *res << std::endl;
  assertLinearInUnknowns(res, index.location);
  RPN rpn;
  if (ASTPlus *plus = res->checkType<ASTPlus>())
    rpn = plus->makeRPNAsRoot();
  else {
    rpn = res->makeRPN();
    rpn.append(RPNNode(RPNTypeContribute));
  }
  // std::cout << "TO RPN\n" << rpn << "\n";

  updateRPNIds(rpn);
  // std::cout << "UPDATE RPN IDs \n" << rpn << "\n";
  return rpn;
}

std::vector<RPN> MeshArithmetic::process() {
  // std::cout << "INPUT\n" << *ast << "\n";

  /*
   * This turn (1,2) * (u, v) to (u, 2 * v)
   * It also put all the sums inside of the final vector.
   * After this call, only one single matrix should exist in the AST (at the
   * root).
   */
  astOfVectorToVectorOfAst();
  auto mat = ast->checkType<ASTMatrix>();
  assert(mat);
  assert(mat->height == unknown.size && mat->width == 1);

  // We have one equation per unknown row
  std::vector<ASTPtr> equations = ast->getChildren();
  std::vector<RPN> rpnList;
  for (ASTPtr &equation : equations)
    rpnList.push_back(equationToRPN(equation));
  return rpnList;
};
