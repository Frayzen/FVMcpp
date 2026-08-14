#pragma once

#include "ast.hpp"

class ASTPlus : public AST {
public:
  template <typename... Args> ASTPlus(Args &&...elements) {
    children = {std::forward<Args>(elements)...};
  }

  std::ostream &print(std::ostream &os) const override { return os << "+"; }
  ASTPtr copy() const override {
    auto res = std::make_shared<ASTPlus>();
    for (auto c : children)
      res->children.push_back(c->copy());
    return res;
  }
};

class ASTMultiply : public AST {
public:
  template <typename... Args> ASTMultiply(Args &&...elements) {
    children = {std::forward<Args>(elements)...};
  }
  std::ostream &print(std::ostream &os) const override { return os << "*"; }
  ASTPtr copy() const override {
    auto res = std::make_shared<ASTMultiply>();
    for (auto c : children)
      res->children.push_back(c->copy());
    return res;
  }
};

std::shared_ptr<ASTPlus> operator+(ASTPtr left, ASTPtr right);
std::shared_ptr<ASTMultiply> operator*(ASTPtr left, ASTPtr right);
std::shared_ptr<ASTPlus> operator-(ASTPtr left, ASTPtr right);
