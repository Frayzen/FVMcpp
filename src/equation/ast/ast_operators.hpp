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

  RPN makeRPN() const override {
    RPN base;
    for (size_t i = 0; i < children.size(); i++) {
      base.append(children[i]->makeRPN());
      if (i != 0)
        base.append(RPNNode(RPNTypePlus));
    }
    return base;
  }

  RPN makeRPNAsRoot() const {
    RPN base;
    for (size_t i = 0; i < children.size(); i++) {
      base.append(children[i]->makeRPN());
      base.append(RPNNode(RPNTypeContribute));
    }
    return base;
  };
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

  RPN makeRPN() const override {
    RPN base;
    for (size_t i = 0; i < children.size(); i++) {
      auto c = children[i];
      base.append(c->makeRPN());
      if (i != 0)
        base.append(RPNNode(RPNTypeMul));
    }
    return base;
  }
};

ASTPtr operator+(ASTPtr left, ASTPtr right);
ASTPtr operator*(ASTPtr left, ASTPtr right);
ASTPtr operator-(ASTPtr left, ASTPtr right);
