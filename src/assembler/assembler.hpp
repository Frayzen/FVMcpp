#pragma once

#include "assembler/assembler_context.hpp"
#include "equation/ast/ast_field.hpp"
#include "equation/check.hpp"
#include "equation/pde/pde.hpp"
#include "equation/rpn/rpn.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "matrix/linsys_mat.hpp"
#include "mesh/mesh.hpp"

class Assembler {
private:
  std::vector<RPN> rpns;
  Location rootLocation;
  bool hasUnknown;
  size_t unknownSize;
  Dimension dimension;

  // The MeshPart that are read by the instructions
  unsigned requiredMeshParts(size_t maxIndices) const;
  RPNStats computeStats();
  AssemblerContext createContext(Mesh &mesh);
  void computeInto(Mesh &mesh, HostView<double **> values);

public:
  Assembler(MeshArithmetic &system)
      : rpns(system.process()), rootLocation(system.index.location),
        hasUnknown(system.hasUnknown), unknownSize(system.unknownSize),
        dimension(system.dimension) {}

  // Linear system of an equation
  LinearSystemMatrix assemble(Mesh &m);

  // Values of an expression without unknown on each item of the mesh
  template <ItemId item> FieldT<item> compute(Mesh &mesh) {
    // CHECK: the field must be on the items the expression is written for
    checkEquation(locationOf<item>() == rootLocation,
                  "an expression on " + toString(rootLocation) +
                      " cannot be stored in a field on " +
                      toString(locationOf<item>()));
    FieldT<item> res(amountItem(mesh.topology, rootLocation), unknownSize);
    computeInto(mesh, res.data);
    return res;
  }

  static size_t amountItem(Topology &topo, Location loc);
};

template <ItemId item, typename Generator>
FieldT<item> makeFieldOn(Mesh &mesh, Generator &generator) {
  MeshArithmetic expression(mesh.dimension(), generator);
  return Assembler(expression).compute<item>(mesh);
}

/*
 * Create a field by evaluating an expression on each item of the mesh. The type
 * of item is deduced from the parameter of the generator:
 *
 *   BoundFaceField boundary = makeField(
 *       mesh, [](const BoundFaceRef &f) { return 2 * position(f, 0); });
 */
template <SumBody<ItemId::cell> Generator>
CellField makeField(Mesh &mesh, Generator &&generator) {
  return makeFieldOn<ItemId::cell>(mesh, generator);
}
template <SumBody<ItemId::face> Generator>
FaceField makeField(Mesh &mesh, Generator &&generator) {
  return makeFieldOn<ItemId::face>(mesh, generator);
}
template <SumBody<ItemId::node> Generator>
NodeField makeField(Mesh &mesh, Generator &&generator) {
  return makeFieldOn<ItemId::node>(mesh, generator);
}
template <SumBody<ItemId::boundary_face> Generator>
BoundFaceField makeField(Mesh &mesh, Generator &&generator) {
  return makeFieldOn<ItemId::boundary_face>(mesh, generator);
}
