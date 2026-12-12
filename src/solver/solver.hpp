#pragma once
#include "matrix/linsys_mat.hpp"

HostView<double *> solve(const LinearSystemMatrix &sys);
