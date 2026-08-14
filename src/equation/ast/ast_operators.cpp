#include "ast_operators.hpp"
#include "equation/ast/ast_values.hpp"

std::shared_ptr<ASTPlus> operator+(ASTPtr left, ASTPtr right) {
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

std::shared_ptr<ASTMultiply> operator*(ASTPtr left, ASTPtr right) {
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

std::shared_ptr<ASTPlus> operator-(ASTPtr left, ASTPtr right) {
  return left + (right * std::make_shared<ASTScalar>(-1));
}
