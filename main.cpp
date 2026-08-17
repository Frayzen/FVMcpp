#include <cassert>
#include <iostream>

#include "assembler/assembler.hpp"
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/pde/pde.hpp"
#include "mesh/mesh.hpp"

int main() {
  std::cout << "==================================================\n";
  std::cout << "   FVM Parallel Expression Solver Test Execution   \n";
  std::cout << "==================================================\n\n";

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {15, 15});

  PDE pde(2, LocationCell, [&](const Unknown &u, const ASTIndex &j) {
    auto m = matrix({{0, 1}, {-1, 0}});
    (void)u;
    (void)j;
    auto I = matrix({{1, 0}, {0, 1}});
    // auto res = matrix({{1}, {2}});
    auto res =
        0.5 * (I * 2) * u(j) + 3 * matrix({{1}, {1}}) +
        sumFaces(j,
                 [&](const ASTIndex &l) {
                   return sumNodes(l, [&](const ASTIndex &r) {
                     return m * (u(r) + 0.5 * u(j));
                   });
                 }) +
        sumFaces(j, [&](const ASTIndex &l) {
          return sumNodes(l, [&](const ASTIndex &r) { return m * u(r); });
        }) * sumFaces(j, [&](const ASTIndex &) {
          return sin(scalar(9) + cos(scalar(3)));
        });
    ;
    return res;
  });

  // auto rpns = pde.process();
  // for (auto rpn : rpns)
  //   std::cout << rpn << std::endl;

  Assembler assembler(pde);
  assembler.assemble(mesh);

  return 0;
}
