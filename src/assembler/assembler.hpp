#pragma once

#include "equation/pde/pde.hpp"
#include "equation/rpn/rpn.hpp"
#include "mesh/mesh.hpp"

class Assembler {
private:
  std::vector<RPN> rpns;
  Location rootLocation;
  void precomputeRequiredMeshConnectivity(Mesh &m, size_t maxIndices);
  void assembleSystem(Mesh &m);

public:
  Assembler(PDE &pde) : rpns(pde.process()), rootLocation(pde.index.location) {}

  void assemble(Mesh &m);
};
