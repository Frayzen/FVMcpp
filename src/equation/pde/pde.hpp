#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include "mesh/dimension.hpp"
#include <cassert>
#include <functional>

class MeshArithmetic {
private:
  void astOfVectorToVectorOfAst();
  RPN equationToRPN(ASTPtr &equation);

public:
  Dimension dimension;
  ASTIndex index;
  Unknown unknown;
  ASTPtr ast;

  MeshArithmetic(
      Dimension dimension, size_t unknownSize, Location location,
      std::function<ASTPtr(const Unknown &u, const ASTIndex &index)> generator)
      : dimension(dimension), index(location), unknown(unknownSize),
        ast(generator(unknown, index)) {}

  std::vector<RPN> process();
};

inline ASTPtr div(const Unknown &u, const ASTIndex &j) {
  assert(j.location == LocationCell);
  return sumCells(j, [&](const ASTIndex &k) { return u(k); });
};
