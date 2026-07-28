#pragma once
#include "mesh/mesh_items/per_item_array.hpp"
#include "pch.hpp"

class Mesh;
void writeSolution(std::string filename, Mesh &mesh, CellArray<double> res);
