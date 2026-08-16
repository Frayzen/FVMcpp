#pragma once

#include "equation/rpn/rpn.hpp"
#include "mesh/mesh.hpp"

class Assembler {
public:
  RPN &rpn;
  Assembler(RPN &rpn) : rpn(rpn) {}

  void assemble(Mesh &m);
};
