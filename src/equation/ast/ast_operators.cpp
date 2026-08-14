#include "ast_operators.hpp"

std::shared_ptr<ASTPlus> operator+(ASTPtr left, ASTPtr right) {
  if (auto sum = std::dynamic_pointer_cast<ASTPlus>(left)) {
    sum->getChildren().push_back(right);
    return sum;
  }
  if (auto sum = std::dynamic_pointer_cast<ASTPlus>(right)) {
    auto children = right->getChildren();
    children.insert(children.begin(), sum);
    return sum;
  }
  return std::make_shared<ASTPlus>(left, right);
}

std::shared_ptr<ASTMultiply> operator*(ASTPtr left, ASTPtr right) {
  return std::make_shared<ASTMultiply>(left, right);
}

std::shared_ptr<ASTPlus> operator-(ASTPtr left, ASTPtr right) {
  return left + (right * std::make_shared<ASTScalar>(-1));
}
