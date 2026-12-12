= Solving the system

Two functions solve a `LinearSystemMatrix`:

#table(
  columns: 3,
  [], [*`solveBiCGStab`*], [*`solve`*],
  [Method], [iterative: improves an approximation], [direct: QR factorisation of Eigen],
  [Runs], [in kernels: all the cores, or a GPU], [on one core],
  [Precision], [the one that is requested], [the best possible],
  [May fail], [if the system is badly conditioned], [rarely],
  [Laplacian, 40 x 40 cells], [0.003 s], [0.7 s],
  [Laplacian, 200 x 200 cells], [0.04 s], [not measured],
)

The times are the ones of an 8 core laptop, in release. *Use `solveBiCGStab` by default*, and `solve` when it does not converge or to check a small case.

```cpp
MeshArithmetic system(2, 1, [](const CellUnknown &u, const CellRef &j) {
  return 5 * u(j) - sumCells(j, [&](const CellRef &k) { return u(k); }) - 1;
});
LinearSystemMatrix matrix = Assembler(system).assemble(mesh);

IterativeResult result = solveBiCGStab(matrix, {.tolerance = 1e-8});
CellField u(result.solution, 1);
std::cout << result.iterations << " iterations" << std::endl;
```

The solution is in the same order as the one of `solve`.

#table(
  columns: 3,
  [*Option*], [*Default*], [*Meaning*],
  [`tolerance`], [$10^(-10)$], [largest accepted $norm(b - A x) slash norm(b)$],
  [`maxIterations`], [10000], [stop after this amount of iterations],
)

An `std::runtime_error` is thrown if the tolerance is not reached: *a returned solution always satisfies it*. Common causes:
- the system has no solution, for example a laplacian with Neumann conditions everywhere and a source that does not compensate them
- the tolerance is lower than the rounding errors, on a very fine mesh: increase it

*A small residual is not a small error.* It tells that the system is solved, not that the mesh is fine enough.

The amount of iterations grows with the size of the mesh: about twice as many when the cells are twice as small.
