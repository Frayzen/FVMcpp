#include <cassert>
#include <iostream>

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
    auto I = matrix({{1, 0}, {0, 1}});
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
        }) * sumFaces(j, [&](const ASTIndex &) { return scalar(9); });
    ;
    return res;
  });

  pde.process();

  return 0;
}
