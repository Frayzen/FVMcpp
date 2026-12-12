#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_function.hpp"
#include "equation/ast/item_ref.hpp"
#include <cassert>
#include <concepts>
#include <memory>
#include <optional>
#include <ostream>

class ASTSet : public AST {
public:
  const IndexRef sourceIndex;
  const IndexRef createdIndex;
  // When present, the set is the cell across this face of the source: it has
  // one item, or none on the boundary
  const std::optional<IndexRef> faceIndex;

  ASTSet(const IndexRef &sourceIndex, const IndexRef &createdIndex,
         const std::optional<IndexRef> &faceIndex = std::nullopt)
      : sourceIndex(sourceIndex), createdIndex(createdIndex),
        faceIndex(faceIndex) {};

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSet(src: " << sourceIndex << " | create: " << createdIndex
              << ")";
  }

  ASTPtr copy() const override;

  RPN makeRPN() const override {
    assert(false && "Cannot make ASTSet RPN");
    return RPN{};
  }
};

// CHECK (compile time): the body of a sum takes a reference to the items that
// are summed (e.g. a CellRef for sumCells) and returns an expression
template <typename Inner, ItemId item>
concept SumBody = requires(Inner inner, ItemRefT<item> index) {
  { inner(index) } -> std::convertible_to<ASTPtr>;
};

class ASTSum : public ASTFunction {
public:
  const std::shared_ptr<ASTSet> set;
  ASTSum(std::shared_ptr<ASTSet> sumSet) : set(sumSet) {}

  // Sum over the `to` items that are connected to the `from` one
  template <ItemId to, ItemId from, SumBody<to> Inner>
    requires ConnectedItems<from, to>
  static ASTPtr over(const ItemRefT<from> &source, Inner &&inner) {
    const ItemRefT<to> created(source.dimension());
    return make(std::make_shared<ASTSet>(source, created), inner(created));
  }

  // "Sum" over the only cell that is across the face, 0 if there is none
  template <SumBody<ItemId::cell> Inner>
  static ASTPtr across(const CellRef &source, const FaceRef &face,
                       Inner &&inner) {
    const CellRef created(source.dimension());
    return make(std::make_shared<ASTSet>(source, created, face),
                inner(created));
  }

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSum(set: " << *set << ")";
  }

  ASTPtr copy() const override;

  RPN makeRPN() const override {
    auto childRpn = children[0]->makeRPN();
    RPNDataSumBegin dataSumBegin{
        .sourceSlot = set->sourceIndex.value,
        .createSlot = set->createdIndex.value,
        .location = set->createdIndex.location,
        .isAcrossFace = set->faceIndex.has_value(),
        .faceSlot = set->faceIndex ? set->faceIndex->value : 0,
    };
    RPNDataSumEnd dataSumEnd{
        .createSlot = dataSumBegin.createSlot,
        .amountChildren = childRpn.nodes.size() + 1,
    };
    RPN res = RPNNode(RPNTypeSumBegin, RPNData{.dataSumBegin = dataSumBegin});
    res.append(childRpn);
    res.append(RPNNode(RPNTypeSumEnd, RPNData{.dataSumEnd = dataSumEnd}));
    return res;
  }

private:
  static ASTPtr make(std::shared_ptr<ASTSet> set, ASTPtr body) {
    auto sum = std::make_shared<ASTSum>(set);
    sum->children.push_back(body);
    return sum;
  }
};

template <ItemId from, SumBody<ItemId::cell> Inner>
  requires ConnectedItems<from, ItemId::cell>
ASTPtr sumCells(const ItemRefT<from> &index, Inner &&inner) {
  return ASTSum::over<ItemId::cell>(index, inner);
}
template <ItemId from, SumBody<ItemId::face> Inner>
  requires ConnectedItems<from, ItemId::face>
ASTPtr sumFaces(const ItemRefT<from> &index, Inner &&inner) {
  return ASTSum::over<ItemId::face>(index, inner);
}
template <ItemId from, SumBody<ItemId::node> Inner>
  requires ConnectedItems<from, ItemId::node>
ASTPtr sumNodes(const ItemRefT<from> &index, Inner &&inner) {
  return ASTSum::over<ItemId::node>(index, inner);
}

// The expression evaluated on the cell that is on the other side of the face f
// of the cell j. It is 0 if f is on the boundary.
template <SumBody<ItemId::cell> Inner>
ASTPtr acrossFace(const CellRef &j, const FaceRef &f, Inner &&inner) {
  return ASTSum::across(j, f, inner);
}

// The expression evaluated on the face f seen as a boundary face. It is 0 if f
// is not on the boundary, this is the counterpart of acrossFace.
template <SumBody<ItemId::boundary_face> Inner>
ASTPtr onBoundary(const FaceRef &f, Inner &&inner) {
  return ASTSum::over<ItemId::boundary_face>(f, inner);
}
