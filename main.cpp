#include <cassert>
#include <iostream>
#include <numbers>
#include <vector>

// Include your custom header files
#include "assembler/assembler.hpp"
#include "io/gnuplot_writer.hpp"
#include "mesh/mesh.hpp"
#include "pde/symbols.hpp"
#include "solver/solver.hpp"

void printRpn(auto rpn, auto datas) {
  // 3. Print the execution order (Stack machine visualization)
  std::cout << "--- Generated RPN Pipeline for GPU Execution ---" << std::endl;
  for (size_t i = 0; i < rpn.size(); ++i) {
    const auto &node = rpn[i];
    std::cout << "Step [" << i << "]: " << opToString(node.type)
              << " | Dim: " << node.rows << "x" << node.cols
              << " | Location: " << node.location;

    if (node.data_size > 0) {
      std::cout << " | Data [";
      for (size_t d = 0; d < node.data_size; ++d) {
        std::cout << datas[node.data_index + d]
                  << (d == node.data_size - 1 ? "" : ", ");
      }
      std::cout << "]";
    }
    std::cout << "\n";
  }
}

int main() {
  std::cout << "==================================================\n";
  std::cout << "   FVM Parallel Expression Solver Test Execution   \n";
  std::cout << "==================================================\n\n";

  int nb = 30;
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {nb, nb});

  // std::cout << "COORD " << mesh.cellBarycenters()[4] << std::endl;

  Symbols s(mesh, 1);
  auto u = s.createUnknown();
  auto x = s.createXVar();
  auto y = s.createYVar();
  auto pi = std::numbers::pi;
  auto pde_system =
      div(grad(u)) + 8 * pi * pi * sin(2 * pi * x) * sin(2 * pi * y);
  std::cout << "PDE SYSTEM IS \n" << pde_system << std::endl;

  auto [global_data, rpn_pipeline] = pde_system.create();
  FVMAssembler assembler(rpn_pipeline, mesh);
  LinearSystemMatrix sys = assembler.assemble(global_data);

  std::cout << "[Main] Pipeline test sequence run terminated successfully.\n ";
  // std::cout << "SYSTEM " << sys << std::endl;

  CellArray<double> res = solve(sys);
  // for (CellId cellId : mesh.topology.cells()) {
  //   std::cout << res[cellId] << std::endl;
  // }

  writeSolution("solution.dat", mesh, res);

  return 0;
}
