= Getting started

== Build

You need CMake, a C++20 compiler and:
- Kokkos 5, to run the computations in parallel. The place where they run (OpenMP, GPU...) is chosen when Kokkos itself is built.
- Eigen 3, to solve the linear systems
- VTK 9, to export the results
- Catch2 v3, which is only used by the tests but that CMake looks for when configuring

On Arch Linux, CMake may warn that `FastFloat` has an incompatible version. This comes from the VTK package and can be ignored.

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
./build/main                               # the example of main.cpp
cmake --build build --target check_quick   # the fast tests
cmake --build build --target check         # all the tests
```

The programs use all the cores. To choose how many: `OMP_NUM_THREADS=4 ./build/main`.

To build this documentation: `typst compile doc/main.typ`.

== A first problem

Let us solve a Poisson problem on the unit square, with $u = 0$ on the boundary:

$ Delta u + 2 pi^2 sin(pi x) sin(pi y) = 0 $

Its solution is $u = sin(pi x) sin(pi y)$, so the result can be checked.

```cpp
#include "assembler/assembler.hpp"
#include "equation/pde/operators.hpp"
#include "export/mesh_exporter.hpp"
#include "solver/solver.hpp"
#include <cmath>
#include <iostream>
#include <numbers>

int main(int argc, char **argv) {
  // Starts Kokkos. Everything else must be created after it.
  Kokkos::ScopeGuard kokkos(argc, argv);
  constexpr double pi = std::numbers::pi;

  // 1. The mesh: from (0, 0) to (1, 1), with 20 x 20 cells
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {20, 20});

  // 2. The boundary condition: a value on each boundary face
  BoundFaceField boundary =
      makeField(mesh, [](const BoundFaceRef &) { return scalar(0); });

  // 3. The equation, for any cell j. Its result must be 0.
  auto poisson = [&](const CellUnknown &u, const CellRef &j) {
    auto source = 2 * pi * pi * sin(pi * position(j, 0)) *
                  sin(pi * position(j, 1));
    return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); }) +
           source;
  };
  MeshArithmetic system(2, 1, poisson); // dimension 2, 1 unknown per cell

  // 4. Assemble and solve
  LinearSystemMatrix matrix = Assembler(system).assemble(mesh);
  auto res = solve(matrix);

  // 5. Compare with the exact solution
  CellField exact = makeField(mesh, [&](const CellRef &j) {
    return sin(pi * position(j, 0)) * sin(pi * position(j, 1));
  });
  double error = 0;
  for (size_t i = 0; i < res.size(); i++)
    error = std::max(error, std::abs(res(i) - exact(i, 0)));
  std::cout << "maximum error: " << error << std::endl;

  // 6. Save everything, to look at it with ParaView
  MeshExporter exporter(mesh);
  exporter.appendField(CellField(res, 1), "u");
  exporter.appendField(exact, "exact");
  exporter.save("poisson.vtu");
}
```

It ends with `maximum error: 0.00204603`. Before that, `assemble` prints the equation it has understood and some statistics, which helps when debugging a scheme.

== Reading the result

The unknown `u` has `unknownSize` rows on each cell, the second parameter of `MeshArithmetic`. Row `r` of cell `j` is at index `j * unknownSize + r`, in the matrix as well as in the result of `solve`.

A `LinearSystemMatrix` can be printed with `std::cout << matrix`. This writes the dense matrix, so keep it for small meshes.

== Where to go next

- _Writing equations_ describes everything that can be used in a lambda.
- _Fields and boundary conditions_ covers coefficients that vary in space, Dirichlet and Neumann.
- _Solving the system_ compares the two solvers: the one used above is slow on large meshes.
- _Exporting the results_ explains how to visualise a field or a solution.
- _Wind tunnel_ computes the flow of the air around an airfoil.
- _How it works_ is for those who want to modify the library.
- _Parallel and GPU_ explains how to write code that also runs on a GPU.
