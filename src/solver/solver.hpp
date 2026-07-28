#pragma once
#include "mesh/mesh_items/per_item_array.hpp"

class LinearSystemMatrix;
CellArray<double> solve(const LinearSystemMatrix &mat);
