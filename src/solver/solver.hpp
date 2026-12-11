#pragma once
#include "matrix/linsys_mat.hpp"

Kokkos::View<double *> solve(const LinearSystemMatrix &sys);
