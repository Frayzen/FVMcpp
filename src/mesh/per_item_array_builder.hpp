#pragma once
#include "mesh/item_id.hpp"
#include "mesh/per_item_array.hpp"
#include <vector>

template <ItemType itemType, typename DataType> class PerItemArrayBuilder {
public:
  PerItemArrayBuilder() = default;

  // Raw pointers + size structure for localized/GPU iteration bounds
  std::vector<size_t> offsets;
  std::vector<std::remove_const_t<DataType>> data;

  // Helper to insert a completely new row of connections
  void appendRow(const std::vector<DataType> &row_data) {
    if (offsets.empty()) {
      offsets.push_back(0);
    }
    data.insert(data.end(), row_data.begin(), row_data.end());
    offsets.push_back(data.size());
  }

  // Number of elements/rows stored inside this structure
  size_t size() const { return offsets.empty() ? 0 : offsets.size() - 1; }

  PerItemArray<itemType, DataType> build() {
    return PerItemArray<itemType, DataType>(offsets, data);
  }
};

template <typename DataType>
using CellArrayBuilder = PerItemArrayBuilder<ItemType::cell, DataType>;

template <typename DataType>
using FaceArrayBuilder = PerItemArrayBuilder<ItemType::face, DataType>;

template <typename DataType>
using NodeArrayBuilder = PerItemArrayBuilder<ItemType::node, DataType>;
