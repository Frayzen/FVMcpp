#include "ast_values.hpp"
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
  return left * std::make_shared<ASTScalar>(1.0 / right);
}
ASTPtr operator/(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(1.0 / left) * right;
}
