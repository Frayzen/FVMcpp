#pragma once
#include "item_id.hpp"
#include "kmock/view.hpp"
#include <vector>

template <ItemType itemType, typename DataType> class PerItemValue {
public:
  static constexpr ItemType type{itemType};
  Kokkos::View<std::remove_const_t<DataType> *> data;

  PerItemValue() = default;
  PerItemValue(size_t s) : data(s) {};
  PerItemValue(std::vector<std::remove_const_t<DataType>> data) : data(data) {};

  PerItemValue(int amountItem) : data(amountItem) {}

  int getSize() const { return data.size(); }

  DataType &operator[](ItemIdT<itemType> i) {
    assert(i < data.size());
    return data(static_cast<size_t>(i));
  }

  auto begin() const { return data.data(); }
  auto end() const { return data.data() + data.size(); }

  const DataType &operator[](ItemIdT<itemType> i) const {
    assert(i < data.size());
    return data[i];
  }
};

template <typename DataType>
using CellValue = PerItemValue<ItemType::cell, DataType>;

template <typename DataType>
using FaceValue = PerItemValue<ItemType::face, DataType>;

template <typename DataType>
using NodeValue = PerItemValue<ItemType::node, DataType>;
