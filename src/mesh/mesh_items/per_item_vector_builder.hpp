#pragma once
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/per_item_vector.hpp"
#include <vector>

template <ItemType itemType, typename DataType> class PerItemVectorBuilder {
public:
  PerItemVectorBuilder() = default;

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

  PerItemVector<itemType, DataType> build() {
    return PerItemVector<itemType, DataType>(offsets, data);
  }
};

template <typename DataType>
using CellVectorBuilder = PerItemVectorBuilder<ItemType::cell, DataType>;

template <typename DataType>
using FaceVectorBuilder = PerItemVectorBuilder<ItemType::face, DataType>;

template <typename DataType>
using NodeVectorBuilder = PerItemVectorBuilder<ItemType::node, DataType>;
