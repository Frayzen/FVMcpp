#pragma once

#include "equation/ast/ast.hpp"

class ASTFunction : public AST {};

class ASTSin : public ASTFunction {
public:
  ASTSin(ASTPtr ptr) { children.push_back(ptr); }

  std::ostream &print(std::ostream &os) const override { return os << "Sin"; }

  ASTPtr copy() const override {
    return std::make_shared<ASTSin>(getChildren()[0]->copy());
  }

  RPN makeRPN() const override {
    RPN res = children[0]->makeRPN();
    res.append(RPNNode(RPNTypeSin));
    return res;
  }
};
inline ASTPtr sin(ASTPtr ptr) { return std::make_shared<ASTSin>(ptr); }

// 1 / child, see operator/
class ASTInverse : public ASTFunction {
public:
  ASTInverse(ASTPtr ptr) { children.push_back(ptr); }

  std::ostream &print(std::ostream &os) const override {
    return os << "Inverse";
  }

  ASTPtr copy() const override {
    return std::make_shared<ASTInverse>(getChildren()[0]->copy());
  }

  RPN makeRPN() const override {
    RPN res = children[0]->makeRPN();
    res.append(RPNNode(RPNTypeInverse));
    return res;
  }
};

class ASTCos : public ASTFunction {
public:
  ASTCos(ASTPtr ptr) { children.push_back(ptr); }

  std::ostream &print(std::ostream &os) const override { return os << "Cos"; }

  ASTPtr copy() const override {
    return std::make_shared<ASTCos>(getChildren()[0]->copy());
  }

  RPN makeRPN() const override {
    RPN res = children[0]->makeRPN();
    res.append(RPNNode(RPNTypeCos));
    return res;
  }
};
inline ASTPtr cos(ASTPtr ptr) { return std::make_shared<ASTCos>(ptr); }
