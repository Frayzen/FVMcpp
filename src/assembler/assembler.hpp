#pragma once

#include "equation/pde/pde.hpp"
#include "equation/rpn/rpn.hpp"
#include "matrix/linsys_mat.hpp"
#include "mesh/mesh.hpp"

class Assembler {
private:
  std::vector<RPN> rpns;
  Location rootLocation;
  void precomputeRequiredMeshConnectivity(Mesh &m, size_t maxIndices);
  void assembleSystem(Mesh &m);
  size_t unknownSize;
  Dimension dimension;

public:
  Assembler(MeshArithmetic &system)
      : rpns(system.process()), rootLocation(system.index.location),
        unknownSize(system.unknown.size), dimension(system.dimension) {}

  LinearSystemMatrix assemble(Mesh &m);
};
