#include <cassert>
#include <iostream>
#include <vector>

// Include your custom header files
#include "expression.hpp"
#include "mesh.hpp"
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

  // 1. Build a basic 1D regular line mesh (3 Cells, 4 Nodes/Faces)
  Mesh<1> mesh;
  mesh.nodes = {{0.0}, {1.0}, {2.0}, {3.0}};

  // Cells -> Nodes mapping
  mesh.cell_to_nodes.appendRow({0, 1}); // Cell 0
  mesh.cell_to_nodes.appendRow({1, 2}); // Cell 1
  mesh.cell_to_nodes.appendRow({2, 3}); // Cell 2

  // Faces -> Nodes mapping (In 1D, each face matches a node index)
  mesh.face_node_indices = {0, 1, 2, 3};

  // Cells -> Faces mapping
  mesh.cell_to_faces.appendRow({0, 1}); // Cell 0 bounded by face 0, 1
  mesh.cell_to_faces.appendRow({1, 2}); // Cell 1 bounded by face 1, 2
  mesh.cell_to_faces.appendRow({2, 3}); // Cell 2 bounded by face 2, 3

  // 2. Define the PDE AST via Expressions: u + div(grad(u)) = 3
  auto u = createUnknown(1, FVMLocation::CellCenter);
  auto pde_system = u + div(grad(u)) - scalar(3.0);

  // 3. Compile/Flatten the AST expression down to RPN pipelines
  auto [global_data, rpn_pipeline] = pde_system.create();
  printRpn(rpn_pipeline, global_data);

  // 4. Initialize and launch the FVM Single-Pass Coefficient tracking Solver
  FVMSolver<1> solver(rpn_pipeline, mesh);

  // This executes your parallel cell thread loops, processes the custom
  // operations, and will run your custom print statements at the end of the
  // loop block.
  solver.solve(global_data);

  std::cout << "[Main] Pipeline test sequence run terminated successfully.\n";
  return 0;
}
