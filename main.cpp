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

  Mesh mesh = createCartesianGrid({0}, {3}, {3});

  // for (CellId cellId = 0; cellId < mesh.topology.numCells(); cellId++) {
  //   auto bary = Coord(mesh.cellBarycenters()[cellId]);
  //   int i = 0;
  //   for (auto faceId : mesh.topology.getCellFaces(cellId)) {
  //     auto normal = mesh.faceNormal(cellId, faceId);
  //     std::cout << normal.normalized() << std::endl;
  //     auto otherId = mesh.topology.getCellNeighbour(cellId, i);
  //     if (cellId == 1) {

  //       auto other = Coord(mesh.cellBarycenters()[otherId]);
  //       auto dist = other.distance(bary);
  //       std::cout << "DIST " << otherId << " " << dist << std::endl;
  //       i++;
  //     }
  //   }
  // }

  auto m = matRows({{1.0, 0.0}, {0.0, -1.0}});

  auto u = createUnknown(1, 2, FVMLocation ::CellCenter);
  auto pde_system = u + div(grad(m * u)) - vec({1.0, 2.0});
  auto [global_data, rpn_pipeline] = pde_system.create();
  double data[1024];
  FVMSolver solver(rpn_pipeline, mesh);
  LocalSolver context(mesh, 1, 1, data);
  MatrixView final_view = solver.solveLocalCell(context, global_data);
  (void)final_view;

  std::cout << "[Main] Pipeline test sequence run terminated successfully.\n ";
  return 0;
}
