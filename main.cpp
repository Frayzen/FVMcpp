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

  Mesh mesh = createCartesianGrid({0}, {3}, {3});
  {
    Symbols s(mesh, 2);
    auto m = s.matRows({{1.0, 0.0}, {0.0, -1.0}});
    auto u = s.createUnknown();
    auto pde_system = u + div(grad(m * u)) - s.vec({1.0, 2.0});
    // std::cout << "PDE IS " << pde_system << std::endl;
    auto [global_data, rpn_pipeline] = pde_system.create();
    double data[1024];
    FVMAssembler solver(rpn_pipeline, mesh);
    LocalAssembler context(mesh, 1, 1, data);
    solver.assembleLocalCell(context, global_data);
  }

  // Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {15, 15});

  // Symbols s(mesh, 1);

  // auto u = s.createUnknown();
  // auto x = s.createXVar();
  // auto y = s.createYVar();

  // constexpr double pi = std::numbers::pi;

  // auto pde = div(grad(u)) + 8.0 * pi * pi * sin(2 * pi * x) * sin(2 * pi *
  // y);

  // auto [global_data, rpn_pipeline] = pde.create();

  // FVMAssembler assembler(rpn_pipeline, mesh);

  // LinearSystemMatrix sys = assembler.assemble(global_data);
  // CellArray<double> res = solve(sys);
  // for (CellId cellId : mesh.topology.cells()) {
  //   std::cout << res[cellId] << std::endl;
  // }

  // writeSolution("solution.dat", mesh, res);

  return 0;
}
