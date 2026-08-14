#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include "equation/ast/ast_values.hpp"
#include <functional>

class PDE {
public:
  ASTIndex index;
  Unknown unknown;
  ASTPtr ast;

  PDE(size_t unknownSize, ASTLocation location,
      std::function<ASTPtr(const Unknown &u, const ASTIndex &index)> generator)
      : index(location), unknown(unknownSize), ast(generator(unknown, index)) {}

  void process() {
    // process
    // 1. invert sum and matrix
    // 2. merge matrices
    // 3. split by row
  };
};
