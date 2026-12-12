#pragma once

#include "matrix/linsys_mat.hpp"
#include "utils/memory.hpp"

struct IterativeOptions {
  // Largest accepted |b - A x| / |b|
  double tolerance = 1e-10;
  size_t maxIterations = 10000;
};

struct IterativeResult {
  HostView<double *> solution; // in the same order as the one of `solve`
  size_t iterations;
  double residual; // |b - A x| / |b|, computed from the solution itself
};

/*
 * Solve the linear system by successive approximations, with the BiCGStab
 * method. The matrix does not have to be symmetric. Everything runs in kernels,
 * and the memory is proportional to the one of the system: unlike `solve`, it
 * is made for large systems.
 *
 * Throws std::runtime_error if the tolerance is not reached. This always
 * happens if the system has no solution, and may happen if it is badly
 * conditioned: use `solve` in this case. If there are several solutions, any of
 * them may be returned.
 */
IterativeResult solveBiCGStab(const LinearSystemMatrix &sys,
                              const IterativeOptions &options = {});
