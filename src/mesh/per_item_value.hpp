#pragma once
#include "item_id.hpp"
#include <vector>

template <ItemType itemType, typename DataType> class PerItemValue {
public:
  static constexpr ItemType type{itemType};
  std::vector<std::remove_const_t<DataType>> data;

  PerItemValue() = default;
  PerItemValue(std::vector<std::remove_const_t<DataType>> data) : data(data) {};

  PerItemValue(int amountItem) : data(amountItem) {}

  int getSize() const { return data.size(); }
  DataType &operator[](ItemIdT<itemType> i) {
    assert(i < data.size());
    return data[i];
  }

  auto begin() const { return data.begin(); }
  auto end() const { return data.end(); }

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
