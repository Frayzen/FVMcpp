= How it works

This part is for those who want to modify the library.

== Libraries

Each folder of `src/` is a library, described by its own `CMakeLists.txt`:

#table(
  columns: 3,
  [*Library*], [*Content*], [*Depends on*],
  [`FVMutils`], [memory of the host and of the device, iterators], [Kokkos],
  [`FVMmesh`], [topology, geometry, values on the items], [`utils`],
  [`FVMmatrix`], [storage of the linear system], [`utils`],
  [`FVMsolver`], [resolution], [`utils`, `matrix`, Eigen],
  [`FVMequation`], [expressions, checks, instructions], [`utils`, `mesh`],
  [`FVMassembler`], [execution of the instructions], [`utils`, `mesh`, `matrix`, `equation`],
  [`FVMeuler`], [flow of a gas, wind tunnel], [`utils`, `mesh`],
  [`FVMio`], [text output for plotting], [`mesh`],
  [`FVMimport`], [reading of a contour], [`mesh`, VTK],
  [`FVMexport`], [VTK output], [`utils`, `mesh`, VTK],
)

They are static libraries, except `utils`: it only has headers, so there is nothing to compile and it is an `INTERFACE` library. `FlimFVM` gathers all of them.

Eigen and VTK are private: they are only included by the `.cpp` files, so that the other libraries do not need them to compile. `MeshExporter` hides its VTK objects behind a pointer for this reason.

*A dependency must be declared.* All the folders share the include directory `src/`, so the compiler does not notice a missing one. The tests `dependencies.<folder>` compare the includes of each folder with its `DEPENDS`, and fail if one is missing or not used.

To add a folder, create its `CMakeLists.txt` and add its name to `FVM_FOLDERS` in `src/CMakeLists.txt`, after the ones it depends on:

```cmake
fvm_add_library(
  myfolder
  SOURCES
  something.cpp
  DEPENDS
  mesh
  PRIVATE_LIBRARIES
  Some::ExternalLibrary)
```

A `find_package` goes in the main `CMakeLists.txt`: everything that links a static library needs to see its private dependencies.

== From the lambda to the matrix

#table(
  columns: 3,
  [*Step*], [*What happens*], [*Where*],
  [1. Build], [The lambda runs *once* and returns a tree (AST)], [`equation/ast`],
  [2. Validate], [Scopes of the indices, linearity], [`equation/pde/validate.cpp`],
  [3. Lower], [The tree becomes one list of instructions (RPN) per row], [`equation/pde/pde.cpp`],
  [4. Run], [The instructions are executed on each item], [`assembler`],
  [5. Solve], [BiCGStab in kernels, or sparse QR factorisation of Eigen], [`solver`],
)

The lambda never sees an actual cell. Its result is plain data, without virtual calls nor pointers to the tree, so that step 4 can run in parallel or on a GPU: see _Parallel and GPU_.

== Lowering

Two transformations bring the tree to a form that can be executed:

+ *The matrices go up* (`astOfVectorToVectorOfAst`). Matrix products are expanded, and a sum of a vector becomes a vector of sums. A single matrix remains, at the root, which gives one scalar expression per row.
+ *The additions go up* (`expandMulAndSum`). Products are distributed and sums are split, until each row is an addition of independent terms. Factors are moved inside of the sums, so that nothing remains to be done on their total.

Each term then contains at most one unknown: it is either a coefficient of the matrix or a known value. This is what allows to send the terms one by one to the system, without storing any intermediate equation.

== Instructions

The instructions are in reverse polish notation: operands first, then the operation, with a stack of numbers. $u_j + 3 - sum_k u_k V_k$ is:

```
Unknown  Contribute
SumBegin  Unknown  MeshVolume  Mul  Scalar(-1)  Mul  SumEnd  Contribute
Scalar(3)  Contribute
NewRow
```

- `Unknown` pushes 1 and remembers which unknown is concerned.
- `Contribute` pops the value. It becomes a coefficient of the matrix if there is a remembered unknown, otherwise its opposite goes to the right hand side.
- `SumBegin` sets an index to the first item. If there is none, it jumps after the `SumEnd`.
- `SumEnd` contributes, then goes back to the beginning of the body if items remain. The final `Contribute` finds an empty stack and does nothing.
- `NewRow` goes to the next row of the unknown.

In the instructions, an index is a small number, its _slot_: 0 is the item of the equation, and each nested sum uses the next one (`updateRPNIds`).

== Storage of the matrix

The matrix is a list of (row, column, value). Each cell writes in its own range of the list, so a first pass counts the coefficients of each cell (`computeCoeffOffsets`) to know where each range starts.

*This count must be exactly the amount of coefficients written by the second pass*, otherwise cells overwrite each other. The same (row, column) may appear several times: the values are added when the matrix is used.

== Fields

`Assembler::compute` runs the same instructions as `assemble`, through `runOnItem`. Only what is done with each contribution changes: it is added to the value of the field instead of going to the system.

An RPN holds the views of the fields it reads, and the instruction `Field` refers to them by position. `RPN::append` shifts these positions when two RPN are joined.

== Adding a quantity

To add something like `volume` or `position`:

+ add its name and its amount of operands to `equation/node_list.hpp`
+ if it has parameters, add a structure to the `RPNData` union in `rpn_node.hpp`
+ create its AST node, inheriting from `ASTAtomic`, and a function that takes _typed_ references
+ in `rpn.cpp`, print it in `toString`. If it uses an index, also renumber it in `updateRPNTreeIds`
+ if it uses an index, check its scope in `validateNode`
+ compute its value in `runOnItem`, in `assembler.cpp`
+ if it reads something from the mesh, add it to `requiredMeshParts`, in the same file

The compiler reports a forgotten `toString` or `runOnItem`, since the `switch` must be exhaustive. *It does not report a forgotten renumbering or scope check*: the wrong item would be read. *Nor a forgotten mesh part*: the instruction would read an empty array. Add a test where the quantity is used in a nested sum.

== Checks

- What types can express is checked at compile time, with concepts and deleted functions.
- `checkEquation` is for mistakes of the user. It throws, also in release.
- `assert` is for what can only be a bug of the library. In the kernels, it is `KOKKOS_ASSERT`.

Each check has a comment starting with `CHECK` that explains it: `grep -rn "CHECK" src` lists them all.

== Tests

There are two suites, each one is a folder of `tests/` and a program:

#table(
  columns: 4,
  [*Suite*], [*Content*], [*Run it*], [*When*],
  [`quick_tests`], [small cases, a few milliseconds each], [`--target check_quick`], [after each change],
  [`deep_tests`], [large meshes, convergence, simulations], [`--target check_deep`], [before a commit],
)

The target `check` runs both. `ctest -L quick` and `ctest -L deep` do the same from the build folder, without compiling. A file added to one of the folders is found automatically. *A quick test is stopped after 10 seconds*: if it becomes slow, move it to `deep/`.

#table(
  columns: 2,
  [*File in `tests/quick/`*], [*Content*],
  [`equation_checks.cpp`], [what must be rejected, including at compile time],
  [`equation_assembly.cpp`], [small systems compared with matrices written by hand],
  [`equation_properties.cpp`], [an equation written in two ways gives the same system],
  [`fields.cpp`], [fields and boundary conditions],
  [`linear_system1d.cpp`, `linear_system2d.cpp`], [Poisson problems],
  [`local_matrix1d.cpp`, `local_1dnonunit.cpp`], [stencil of an interior cell],
  [`bicgstab.cpp`], [iterative solver, compared with the direct one],
  [`coord.cpp`, `meshes.cpp`, `geometry.cpp`, `mesh_normals.cpp`], [geometry],
  [`topology.cpp`], [connectivity of the cells, faces and nodes],
  [`euler.cpp`], [gas, fluxes, small flows, airfoil mesh],
  [`mesh_exporter.cpp`], [files written by `MeshExporter`, read back with VTK],
  [`device_mesh.cpp`], [the mesh read by the kernels, compared with the one of the host],
)

#table(
  columns: 2,
  [*File in `tests/deep/`*], [*Content*],
  [`convergence.cpp`], [the error is divided by 4 when the cells are twice as small],
  [`large_meshes.cpp`], [large systems compared with the same equation computed with loops],
  [`bicgstab.cpp`], [random and large systems],
  [`euler.cpp`], [wind tunnel up to Mach 16, shocks compared with their exact solution],
)

`tests/common/` has what both suites use. Two other kinds of tests are only run by CTest: `dependencies.*` (quick) and `gpu.*` (deep, see _Parallel and GPU_).
