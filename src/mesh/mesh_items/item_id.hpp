#pragma once

#include "utils/memory.hpp"
#include <cstdint>
#include <limits>

enum class ItemId {
  node = 0,
  edge = 1,
  face = 2,
  cell = 3,

  boundary_node = 4,
  boundary_edge = 5,
  boundary_face = 6,
  boundary_cell = 7,
};

using ItemIdBaseType = uint32_t;
constexpr ItemIdBaseType invalidElement =
    std::numeric_limits<ItemIdBaseType>::max();

template <ItemId item_type> class ItemIdT {
public:
  using base_type = ItemIdBaseType;

private:
  base_type m_id;

public:
  KOKKOS_FUNCTION constexpr operator const base_type &() const { return m_id; }

  KOKKOS_FUNCTION constexpr ItemIdT operator++(int) { return ItemIdT{m_id++}; }

  KOKKOS_FUNCTION constexpr ItemIdT &operator++() {
    ++m_id;
    return *this;
  }

  KOKKOS_FUNCTION constexpr ItemIdT &operator=(base_type id) {
    m_id = id;
    return *this;
  }

  constexpr ItemIdT &operator=(const ItemIdT &) = default;

  constexpr ItemIdT &operator=(ItemIdT &&) = default;

  KOKKOS_FUNCTION constexpr ItemIdT(base_type id) : m_id{id} {}

  constexpr ItemIdT(const ItemIdT &) = default;

  constexpr ItemIdT(ItemIdT &&) = default;

  constexpr ItemIdT() = default;

  ~ItemIdT() = default;

  template <ItemId other_item_type> ItemIdT(const ItemIdT<other_item_type> &) {
    static_assert(other_item_type == item_type, "wrong type of item");
  }

  template <ItemId other_item_type>
  ItemIdT &operator=(const ItemIdT<other_item_type> &) {
    static_assert(other_item_type == item_type, "wrong type of item");
  }

  template <ItemId other_item_type>
  ItemIdT &operator=(ItemIdT<other_item_type> &&) {
    static_assert(other_item_type == item_type, "wrong type of item");
  }
};

using NodeId = ItemIdT<ItemId::node>;
using EdgeId = ItemIdT<ItemId::edge>;
using FaceId = ItemIdT<ItemId::face>;
using CellId = ItemIdT<ItemId::cell>;

using BoundNodeId = ItemIdT<ItemId::boundary_node>;
using BoundEdgeId = ItemIdT<ItemId::boundary_edge>;
using BoundFaceId = ItemIdT<ItemId::boundary_face>;
using BoundCellId = ItemIdT<ItemId::boundary_cell>;

constexpr auto EmptyItem = std::numeric_limits<NodeId::base_type>::max();
