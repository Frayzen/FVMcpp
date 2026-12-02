#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_unknown.hpp"
#include <cassert>
#include <functional>

class PDE {
private:
  void astOfVectorToVectorOfAst();
  RPN equationToRPN(ASTPtr &equation);

public:
  ASTIndex index;
  Unknown unknown;
  ASTPtr ast;

  PDE(size_t unknownSize, Location location,
      std::function<ASTPtr(const Unknown &u, const ASTIndex &index)> generator)
      : index(location), unknown(unknownSize), ast(generator(unknown, index)) {}
  std::vector<RPN> process();
};
