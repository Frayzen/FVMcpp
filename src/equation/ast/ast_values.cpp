#include "ast_values.hpp"
#include "equation/ast/ast_function.hpp"
#include "equation/ast/ast_operators.hpp"

ASTPtr operator+(ASTPtr left, double right) {
  return left + std::make_shared<ASTScalar>(right);
}
ASTPtr operator+(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(left) + right;
}

ASTPtr operator*(ASTPtr left, double right) {
  return left * std::make_shared<ASTScalar>(right);
}
ASTPtr operator*(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(left) * right;
}

ASTPtr operator-(ASTPtr left, double right) {
  return left + std::make_shared<ASTScalar>(-right);
}
ASTPtr operator-(double left, ASTPtr right) { return (-1) * right + left; }

ASTPtr operator/(ASTPtr left, double right) {
  // CHECK: dividing by zero
  checkEquation(right != 0, "division by zero");
  return left * std::make_shared<ASTScalar>(1.0 / right);
}
ASTPtr operator/(ASTPtr left, ASTPtr right) {
  checkEquation(right != nullptr, "an operand is an empty expression");
  if (auto scalar = right->checkType<ASTScalar>())
    return left / scalar->scalar;
  return left * std::make_shared<ASTInverse>(right);
}
ASTPtr operator/(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(left) / right;
}
