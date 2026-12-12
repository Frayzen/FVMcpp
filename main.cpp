#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <string>

#include "assembler/assembler.hpp"
#include "equation/pde/operators.hpp"
#include "export/mesh_exporter.hpp"
#include "mesh/mesh.hpp"
#include "solver/bicgstab.hpp"

/*
 * Solve laplacian(u) = 0 on the unit square, with u = sin(pi x) on the top side
 * and u = 0 on the others. The result is saved in laplacian.vtu.
 */
int main(int argc, char **argv) {
  // Starts Kokkos, and stops it once everything else is destroyed
  Kokkos::ScopeGuard kokkos(argc, argv);

  constexpr double pi = std::numbers::pi;
  const std::string filename = "laplacian.vtu";

  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {100, 100});

  // y is 1 on the top side and 0 on the bottom one, sin(pi x) is 0 on the left
  // and right ones
  BoundFaceField boundary = makeField(mesh, [](const BoundFaceRef &b) {
    return sin(pi * position(b, 0)) * position(b, 1);
  });

  MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
    return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); });
  });

  LinearSystemMatrix matrix = Assembler(system).assemble(mesh);
  const IterativeResult result = solveBiCGStab(matrix);
  std::cout << "Solved in " << result.iterations << " iterations" << std::endl;
  CellField solution(result.solution, 1);

  // Compare with the exact solution: sin(pi x) sinh(pi y) / sinh(pi)
  CellField exact(mesh.topology.numCells(), 1);
  auto centers = mesh.cellBarycenters();
  double error = 0;
  for (CellId cell : mesh.topology.cells()) {
    exact(cell, 0) = std::sin(pi * centers(cell, 0)) *
                     std::sinh(pi * centers(cell, 1)) / std::sinh(pi);
    error = std::max(error, std::abs(solution(cell, 0) - exact(cell, 0)));
  }
  std::cout << "Maximum error: " << error << std::endl;

  MeshExporter exporter(mesh);
  exporter.appendField(solution, "u");
  exporter.appendField(exact, "exact");
  exporter.save(filename);
  std::cout << "Saved in " << filename << std::endl;

  return 0;
}
