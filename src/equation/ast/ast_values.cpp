#include "ast_values.hpp"
#include "equation/ast/ast_operators.hpp"

auto operator+(ASTPtr left, double right) {
  return left + std::make_shared<ASTScalar>(right);
}
auto operator+(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(left) + right;
}

auto operator*(ASTPtr left, double right) {
  return left * std::make_shared<ASTScalar>(right);
}
auto operator*(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(left) * right;
}

auto operator-(ASTPtr left, double right) {
  return left + std::make_shared<ASTScalar>(-right);
}
auto operator-(double left, ASTPtr right) { return (-1) * right + left; }

auto operator/(ASTPtr left, double right) {
  return left * std::make_shared<ASTScalar>(1.0 / right);
}
auto operator/(double left, ASTPtr right) {
  return std::make_shared<ASTScalar>(1.0 / left) * right;
}
