#include <Kokkos_Core.hpp>
#include <cassert>
#include <iostream>

#include "assembler/assembler.hpp"
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_mesh.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_values.hpp"
#include "equation/pde/pde.hpp"
#include "mesh/mesh.hpp"
#include "solver/solver.hpp"

int main(int argc, char *argv[]) {
  // Must outlive every Kokkos::View: initializes here, finalizes on scope exit
  Kokkos::ScopeGuard kokkos(argc, argv);

  std::cout << "==================================================\n";
  std::cout << "   FVM Parallel Expression Solver Test Execution   \n";
  std::cout << "==================================================\n\n";

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {2, 2});

  MeshArithmetic system(
      2, 2, LocationCell, [&](const Unknown &u, const ASTIndex &j) {
        return u(j) + 3 -
               sumCells(j, [&](const ASTIndex &k) { return u(k) * volume(k); });
      });

  Assembler assembler(system);
  LinearSystemMatrix mat = assembler.assemble(mesh);
  std::cout << mat << std::endl;

  auto res = solve(mat);
  for (size_t i = 0; i < res.size(); i++)
    std::cout << "res [" << i << "] = " << res(i) << std::endl;

  return 0;
}
