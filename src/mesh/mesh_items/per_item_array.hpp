#pragma once
#include "item_id.hpp"
#include "mesh/mesh_items/item_values.hpp"
#include "utils/memory.hpp"
#include <cassert>

template <ItemId itemType, typename DataType> class PerItemArray {
public:
  static constexpr ItemId type{itemType};
  HostView<std::remove_const_t<DataType> **> data;

  PerItemArray() = default;
  PerItemArray(HostView<std::remove_const_t<DataType> **> view) : data(view) {};
  PerItemArray(int amountArray, int arraySize)
      : data("itemArray", amountArray, arraySize) {}

  size_t size() const { return data.extent(0); }
  size_t getItemSize() const { return data.extent(1); }

  ItemValues<DataType> operator[](ItemIdT<itemType> i) {
    assert(static_cast<size_t>(i) < size());
    auto sub = Kokkos::subview(data, static_cast<size_t>(i), Kokkos::ALL);
    return ItemValues<DataType>(sub);
  }

  auto begin() const { return data.data(); }
  auto end() const { return data.data() + data.size(); }

  const ItemValues<DataType> operator[](ItemIdT<itemType> i) const {
    assert(static_cast<size_t>(i) < size());
    auto sub = Kokkos::subview(data, static_cast<size_t>(i), Kokkos::ALL);
    return ItemValues<DataType>(sub);
  }

  DataType &operator()(ItemIdT<itemType> i, size_t j) {
    return data(static_cast<size_t>(i), j);
  }

  const DataType &operator()(ItemIdT<itemType> i, size_t j) const {
    return data(static_cast<size_t>(i), j);
  }
};

template <typename DataType>
using CellArray = PerItemArray<ItemId::cell, DataType>;

template <typename DataType>
using FaceArray = PerItemArray<ItemId::face, DataType>;

template <typename DataType>
using NodeArray = PerItemArray<ItemId::node, DataType>;
