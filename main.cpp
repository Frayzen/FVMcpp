#include <cassert>
#include <iostream>
#include <vector>

// Include your custom header files
#include "expression.hpp"
#include "mesh/mesh.hpp"
#include "rpn_node.hpp"
#include "solver.hpp"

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

  std::vector<double> from = {0.0, 0.0};
  std::vector<double> to = {3.0, 2.0};
  std::vector<int> amountCells = {3, 2}; // 3x2 cells (dx=1.0, dy=1.0)
                                         //
  Mesh mesh = createCartesianGrid(from, to, amountCells);

  std::cout << mesh.topology << std::endl;

  for (double vol : mesh.cellVolumes()) {
    std::cout << "VOLUME " << vol << std::endl;
  }

  for (double vol : mesh.faceSurfaces()) {
    std::cout << "FACE SURF " << vol << std::endl;
  }

  // // 2. Define the PDE AST
  // auto u = createUnknown(1, 2, FVMLocation::CellCenter);
  // auto m = matRows({{1.0, 0.0}, {0.0, -1.0}});
  // auto pde_system = u + div(grad(m * u)) - vec({1.0, 2.0});

  // // 3. Compile/Flatten the AST expression down to RPN pipelines
  // auto [global_data, rpn_pipeline] = pde_system.create();
  // printRpn(rpn_pipeline, global_data);

  // // 4. Initialize and launch the FVM Single-Pass Coefficient tracking
  // Solver FVMSolver solver(rpn_pipeline, mesh);

  // // This executes your parallel cell thread loops, processes the custom
  // // operations, and will run your custom print statements at the end of
  // the
  // // loop block.
  // solver.solve(global_data);

  // std::cout << "[Main] Pipeline test sequence run terminated
  // successfully.\n";
  return 0;
}
