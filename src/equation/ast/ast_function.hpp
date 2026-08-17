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
    res.append(RPNNode(RpnTypeSin));
    return res;
  }
};
inline ASTPtr sin(ASTPtr ptr) { return std::make_shared<ASTSin>(ptr); }

class ASTCos : public ASTFunction {
public:
  ASTCos(ASTPtr ptr) { children.push_back(ptr); }

  std::ostream &print(std::ostream &os) const override { return os << "Cos"; }

  ASTPtr copy() const override {
    return std::make_shared<ASTCos>(getChildren()[0]->copy());
  }

  RPN makeRPN() const override {
    RPN res = children[0]->makeRPN();
    res.append(RPNNode(RpnTypeCos));
    return res;
  }
};
inline ASTPtr cos(ASTPtr ptr) { return std::make_shared<ASTCos>(ptr); }
