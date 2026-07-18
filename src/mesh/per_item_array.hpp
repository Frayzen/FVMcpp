#pragma once
#include "item_id.hpp"
#include "kmock/view.hpp"
#include "mesh/item_values.hpp"

template <ItemType itemType, typename DataType> class PerItemArray {
public:
  static constexpr ItemType type{itemType};
  Kokkos::View<std::remove_const_t<DataType> **> data;

  PerItemArray() = default;
  PerItemArray(int amountArray, int arraySize) : data(amountArray, arraySize) {}

  size_t getSize() const { return data.extent(0); }
  size_t getItemSize() const { return data.extent(1); }

  ItemValues<DataType> operator[](ItemIdT<itemType> i) {
    assert(static_cast<size_t>(i) < getSize());
    auto sub = Kokkos::subview(data, static_cast<size_t>(i), Kokkos::ALL);
    return ItemValues<DataType>(sub);
  }

  auto begin() const { return data.data(); }
  auto end() const { return data.data() + data.size(); }

  const DataType &operator[](ItemIdT<itemType> i) const {
    assert(i < data.size());
    return data[i];
  }
};

template <typename DataType>
using CellArray = PerItemArray<ItemType::cell, DataType>;

template <typename DataType>
using FaceArray = PerItemArray<ItemType::face, DataType>;

template <typename DataType>
using NodeArray = PerItemArray<ItemType::node, DataType>;
