#include <cassert>
#include <iostream>

#include "assembler/assembler.hpp"
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_values.hpp"
#include "equation/pde/pde.hpp"
#include "mesh/mesh.hpp"

int main() {
  std::cout << "==================================================\n";
  std::cout << "   FVM Parallel Expression Solver Test Execution   \n";
  std::cout << "==================================================\n\n";

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {3, 3});

  // PDE pde(1, LocationCell, [&](const Unknown &u, const ASTIndex &j) {
  //   return u(j) + 3 - sumCells(j, [&](const ASTIndex &k) { return -1 * u(k);
  //   });
  // });

  PDE pde(3, LocationCell, [&](const Unknown &u, const ASTIndex &j) {
    return u(j) + 3 - sumCells(j, [&](const ASTIndex &k) { return -1 * u(k); });
  });

  // auto rpns = pde.process();
  // for (auto rpn : rpns)
  //   std::cout << rpn << std::endl;

  Assembler assembler(pde);
  assembler.assemble(mesh);

  return 0;
}
