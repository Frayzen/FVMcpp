#include "pde.hpp"
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/check.hpp"
#include "equation/pde/validate.hpp"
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
  if (auto resMat = res->checkType<ASTMatrix>()) {
    // CHECK: dividing by a matrix is not dividing by each of its coefficients
    checkEquation(!sum.checkType<ASTInverse>(),
                  "division by a vector or a matrix");
    for (size_t i = 0; i < resMat->height; i++) {
      for (size_t j = 0; j < resMat->width; j++) {
        auto dup = sum.copy();
        dup->getChildren()[0] = (*resMat)(i, j)->copy();
        (*resMat)(i, j) = dup;
      }
    }
    return resMat->shared_from_this();
  }
  return sum.shared_from_this();
}

static bool containsSumOver(const ASTPtr &ast, const IndexRef &createdIndex) {
  if (auto sum = ast->checkType<ASTSum>())
    if (sum->set->createdIndex.value == createdIndex.value)
      return true;
  for (const ASTPtr &child : ast->getChildren())
    if (containsSumOver(child, createdIndex))
      return true;
  return false;
}

// a * sum(b) = sum(b * a): each item of a sum is directly added to the system,
// so there cannot be any operation left to apply on its total
static ASTPtr moveFactorsIntoSum(ASTPtr product) {
  if (!product->checkType<ASTMultiply>())
    return product;
  auto &factors = product->getChildren();
  auto sumIt =
      std::find_if(factors.begin(), factors.end(), [](const ASTPtr &factor) {
        return factor->checkType<ASTSum>();
      });
  if (sumIt == factors.end())
    return product;

  ASTPtr res = (*sumIt)->copy();
  ASTPtr body = res->getChildren()[0];
  for (auto it = factors.begin(); it != factors.end(); ++it) {
    if (it == sumIt)
      continue;
    // CHECK: the same sum twice would iterate twice on the same index at once
    checkEquation(
        !containsSumOver(*it, res->checkType<ASTSum>()->set->createdIndex),
        "a sum is multiplied by itself");
    body = body * *it;
  }
  res->getChildren()[0] = moveFactorsIntoSum(body);
  return res;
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
      for (ASTPtr &product : createdPlusChildren)
        product = moveFactorsIntoSum(product);
      if (createdPlusChildren.size() == 1)
        return createdPlusChildren[0];
      return createdPlus->shared_from_this();
    }
    if (auto sum = node.checkType<ASTSum>()) {
      auto &child = sum->getChildren()[0];
      if (child->checkType<ASTPlus>()) {
        sum->getChildren().clear();
        auto build = std::make_shared<ASTPlus>();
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
  // A scalar is a vector of one row
  if (!ast->checkType<ASTMatrix>() && (!hasUnknown || unknownSize == 1)) {
    auto vector = std::make_shared<ASTMatrix>(1, 1);
    vector->getChildren().push_back(ast);
    ast = vector;
  }
}

RPN MeshArithmetic::equationToRPN(ASTPtr &equation) {
  // std::cout << "CHECK\n" << *c << "\n";
  ASTPtr res = expandMulAndSum(equation);
  // std::cout << "EXPAND MUL AND SUM\n" << *res << std::endl;
  // CHECK: without any unknown the row of the matrix is empty, hence singular.
  // Done after the expansion since terms such as 0 * u are removed by it.
  checkEquation(!hasUnknown || containsUnknown(res),
                "a row does not depend on any unknown");
  RPN rpn;
  if (ASTPlus *plus = res->checkType<ASTPlus>())
    rpn = plus->makeRPNAsRoot();
  else {
    rpn = res->makeRPN();
    rpn.append(RPNNode(RPNTypeContribute));
  }
  // std::cout << "TO RPN\n" << rpn << "\n";

  updateRPNIds(rpn, index.value);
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
  // CHECK: there must be exactly one equation per row of the unknown
  checkEquation(mat != nullptr,
                "it must be a vector with one row per row of the unknown");
  if (!hasUnknown)
    unknownSize = mat->height;
  checkEquation(mat->height == unknownSize && mat->width == 1,
                "expected a " + std::to_string(unknownSize) +
                    "x1 vector, got a " + mat->sizeToString() + " matrix");

  // We have one equation per unknown row
  std::vector<ASTPtr> equations = ast->getChildren();
  std::vector<RPN> rpnList;
  for (ASTPtr &equation : equations)
    rpnList.push_back(equationToRPN(equation));
  return rpnList;
};
