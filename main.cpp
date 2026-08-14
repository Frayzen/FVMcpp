#include <cassert>
#include <iostream>

// Include your custom header files
#include "equation/ast/ast.hpp"
#include "equation/ast/pde.hpp"
#include "mesh/mesh.hpp"

int main() {
  std::cout << "==================================================\n";
  std::cout << "   FVM Parallel Expression Solver Test Execution   \n";
  std::cout << "==================================================\n\n";

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {15, 15});

  PDE pde(2, ASTLocationCell, [&](const Unknown &u, const ASTIndex &j) {
    auto res = matrix({{u(j), 1}, {-1, 0}}) * u(j) +
               sumFaces(j, [&](const ASTIndex &l) { return u(l); });
    std::cout << *res << std::endl;
    return res;
  });

  pde.process();

  return 0;
}
