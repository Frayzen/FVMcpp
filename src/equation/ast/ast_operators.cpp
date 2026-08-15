#include "ast_operators.hpp"
#include "equation/ast/ast_values.hpp"

static bool isZero(ASTPtr &ast) {
  if (auto scalar = ast->checkType<ASTScalar>())
    return scalar->scalar == 0.0;
  return false;
}

ASTPtr operator+(ASTPtr left, ASTPtr right) {
  if (isZero(left))
    return right;
  if (isZero(right))
    return left;
  if (auto lScal = left->checkType<ASTScalar>())
    if (auto rScal = right->checkType<ASTScalar>())
      return std::make_shared<ASTScalar>(lScal->scalar + rScal->scalar);

  if (auto lPlus = std::dynamic_pointer_cast<ASTPlus>(left)) {
    auto &children = lPlus->getChildren();
    if (auto rPlus = std::dynamic_pointer_cast<ASTPlus>(right)) {
      for (auto c : rPlus->getChildren())
        children.push_back(c->copy());
    } else
      children.push_back(right->copy());
    return lPlus;
  }
  if (auto rPlus = std::dynamic_pointer_cast<ASTPlus>(right)) {
    auto &children = right->getChildren();
    children.insert(children.begin(), left->copy());
    return rPlus;
  }
  return std::make_shared<ASTPlus>(left->copy(), right->copy());
}

ASTPtr operator*(ASTPtr left, ASTPtr right) {
  if (isZero(left) || isZero(right))
    return std::make_shared<ASTScalar>(0);
  if (auto lScal = left->checkType<ASTScalar>())
    if (auto rScal = right->checkType<ASTScalar>())
      return std::make_shared<ASTScalar>(lScal->scalar * rScal->scalar);

  if (auto lMul = std::dynamic_pointer_cast<ASTMultiply>(left)) {
    auto &children = lMul->getChildren();
    if (auto rMul = right->checkType<ASTMultiply>()) {
      for (auto c : rMul->getChildren())
        children.push_back(c->copy());
    } else
      children.push_back(right);
    return lMul;
  }
  if (auto rMul = std::dynamic_pointer_cast<ASTMultiply>(right)) {
    auto &children = right->getChildren();
    children.insert(children.begin(), left->copy());
    return rMul;
  }
  return std::make_shared<ASTMultiply>(left->copy(), right->copy());
}

ASTPtr operator-(ASTPtr left, ASTPtr right) {
  return left + (right * std::make_shared<ASTScalar>(-1));
}
