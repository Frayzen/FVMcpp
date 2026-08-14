#pragma once

#include "ast.hpp"
#include "equation/ast/ast_values.hpp"

class ASTPlus : public AST {
public:
  ASTPlus(ASTPtr left, ASTPtr right) {
    children.push_back(left);
    children.push_back(right);
  }

  std::ostream &print(std::ostream &os) const override { return os << "+"; }
};

class ASTMultiply : public AST {
public:
  ASTMultiply(ASTPtr left, ASTPtr right) {
    children.push_back(left);
    children.push_back(right);
  }
  std::ostream &print(std::ostream &os) const override { return os << "*"; }
};

std::shared_ptr<ASTPlus> operator+(ASTPtr left, ASTPtr right);
std::shared_ptr<ASTMultiply> operator*(ASTPtr left, ASTPtr right);
std::shared_ptr<ASTPlus> operator-(ASTPtr left, ASTPtr right);
