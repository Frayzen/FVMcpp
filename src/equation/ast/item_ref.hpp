#pragma once

#include "equation/index.hpp"
#include "equation/location.hpp"
#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include <cstddef>
#include <ostream>

/*
 * An ItemIdT (CellId, FaceId, ...) is the id of one actual item of the mesh.
 * An ItemRefT (CellRef, FaceRef, ...) is its symbolic counterpart: the letter j
 * or k of an equation, that stands for any item of the given type.
 */

// CHECK (compile time): only nodes, faces (all, or the boundary ones) and cells
// can be iterated on by the assembler, so there is no such thing as a reference
// to an edge.
template <ItemId item>
concept ReferenceableItem =
    item == ItemId::node || item == ItemId::face || item == ItemId::cell ||
    item == ItemId::boundary_face;

template <ItemId item>
  requires ReferenceableItem<item>
constexpr Location locationOf() {
  if constexpr (item == ItemId::node)
    return LocationNode;
  else if constexpr (item == ItemId::face)
    return LocationFace;
  else if constexpr (item == ItemId::boundary_face)
    return LocationBoundFace;
  else
    return LocationCell;
}

// CHECK (compile time): only these connectivities are known by the
// IteratorManager, so summing over any other one could not be assembled.
template <ItemId from, ItemId to>
concept ConnectedItems =
    (from == ItemId::cell &&
     (to == ItemId::node || to == ItemId::face || to == ItemId::cell)) ||
    (from == ItemId::face && to == ItemId::boundary_face);

template <ItemId item>
  requires ReferenceableItem<item>
class ItemRefT;

/*
 * Type erased ItemRefT, this is what the AST nodes store. An ItemRefT converts
 * to an IndexRef, but never the other way around.
 */
class IndexRef {
public:
  const IndexSlot value;
  const Location location;
  // Of the system the index belongs to
  const Dimension dimension;

  friend std::ostream &operator<<(std::ostream &os, const IndexRef &ref) {
    return os << "IndexRef(" << static_cast<size_t>(ref.value) << " at "
              << ref.location << ")";
  }

private:
  IndexRef(IndexSlot value, Location location, Dimension dimension)
      : value(value), location(location), dimension(dimension) {}

  // Shared by every item type, so that a value identifies a single index
  static inline IndexSlot nextValue = 0;

  template <ItemId item>
    requires ReferenceableItem<item>
  friend class ItemRefT;
};

template <ItemId item>
  requires ReferenceableItem<item>
class ItemRefT {
private:
  IndexRef ref;

  // CHECK (compile time): a reference only comes from a MeshArithmetic or from
  // a sum. It cannot be made up from an integer or from the id of a mesh item.
  ItemRefT(Dimension dimension)
      : ref(IndexRef::nextValue++, locationOf<item>(), dimension) {}
  friend class MeshArithmetic;
  friend class ASTSum;

public:
  // CHECK (compile time): a CellRef is not a FaceRef. This is deleted instead
  // of using a static_assert, so that concepts can detect it.
  template <ItemId other>
    requires(other != item)
  ItemRefT(const ItemRefT<other> &) = delete;

  operator const IndexRef &() const { return ref; }
  Dimension dimension() const { return ref.dimension; }
};

using NodeRef = ItemRefT<ItemId::node>;
using FaceRef = ItemRefT<ItemId::face>;
using CellRef = ItemRefT<ItemId::cell>;
using BoundFaceRef = ItemRefT<ItemId::boundary_face>;
