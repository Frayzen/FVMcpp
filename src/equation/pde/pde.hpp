#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include "equation/ast/item_ref.hpp"
#include "equation/check.hpp"
#include "equation/pde/validate.hpp"
#include "mesh/dimension.hpp"
#include <concepts>

// CHECK (compile time): the unknown and the index of an equation are on the
// same type of item, and the equation returns an expression
template <typename Generator, ItemId item>
concept EquationOn =
    requires(Generator generator, const UnknownT<item> &u, ItemRefT<item> j) {
      { generator(u, j) } -> std::convertible_to<ASTPtr>;
    };

/*
 * What is computed on each item (cell, face, ...) of a mesh. This is either:
 * - an equation, written with an unknown: see Assembler::assemble
 * - an expression that can directly be evaluated, written without any unknown:
 *   see Assembler::compute and makeField
 */
class MeshArithmetic {
private:
  void astOfVectorToVectorOfAst();
  RPN equationToRPN(ASTPtr &equation);

  template <ItemId item, typename Generator>
  MeshArithmetic(Dimension dimension, const UnknownT<item> &unknown,
                 const ItemRefT<item> &index, Generator &generator)
      : dimension(dimension), index(index), hasUnknown(true),
        unknownSize(unknown.size), ast(generator(unknown, index)) {
    // CHECK: meshes only exist in 1D, 2D and 3D
    checkEquation(dimension >= 1 && dimension <= 3,
                  "the dimension must be 1, 2 or 3");
    validateEquation(ast, this->index);
  }

  template <ItemId item, typename Generator>
  MeshArithmetic(Dimension dimension, const ItemRefT<item> &index,
                 Generator &generator)
      : dimension(dimension), index(index), hasUnknown(false), unknownSize(0),
        ast(generator(index)) {
    checkEquation(dimension >= 1 && dimension <= 3,
                  "the dimension must be 1, 2 or 3");
    validateEquation(ast, this->index);
    // CHECK: the unknown of another system may have been captured
    checkEquation(!containsUnknown(ast),
                  "an unknown is used in an expression without unknown");
  }

public:
  Dimension dimension;
  IndexRef index;
  bool hasUnknown;
  // Amount of rows. Without unknown, it is only known once processed.
  size_t unknownSize;
  ASTPtr ast;

  // The location of the equation is deduced from the generator parameters:
  //  [](const CellUnknown &u, const CellRef &j) { ... }
  template <EquationOn<ItemId::cell> Generator>
  MeshArithmetic(Dimension dimension, size_t unknownSize, Generator &&generator)
      : MeshArithmetic(dimension, CellUnknown(unknownSize), CellRef(dimension),
                       generator) {}

  template <EquationOn<ItemId::face> Generator>
  MeshArithmetic(Dimension dimension, size_t unknownSize, Generator &&generator)
      : MeshArithmetic(dimension, FaceUnknown(unknownSize), FaceRef(dimension),
                       generator) {}

  template <EquationOn<ItemId::node> Generator>
  MeshArithmetic(Dimension dimension, size_t unknownSize, Generator &&generator)
      : MeshArithmetic(dimension, NodeUnknown(unknownSize), NodeRef(dimension),
                       generator) {}

  // Without unknown, the amount of rows is the one of the returned expression:
  //  [](const BoundFaceRef &f) { ... }
  template <SumBody<ItemId::cell> Generator>
  MeshArithmetic(Dimension dimension, Generator &&generator)
      : MeshArithmetic(dimension, CellRef(dimension), generator) {}

  template <SumBody<ItemId::face> Generator>
  MeshArithmetic(Dimension dimension, Generator &&generator)
      : MeshArithmetic(dimension, FaceRef(dimension), generator) {}

  template <SumBody<ItemId::node> Generator>
  MeshArithmetic(Dimension dimension, Generator &&generator)
      : MeshArithmetic(dimension, NodeRef(dimension), generator) {}

  template <SumBody<ItemId::boundary_face> Generator>
  MeshArithmetic(Dimension dimension, Generator &&generator)
      : MeshArithmetic(dimension, BoundFaceRef(dimension), generator) {}

  std::vector<RPN> process();
};
