#pragma once
#include "mesh/item_id.hpp"
#include "utils/ordered_iterator.hpp"
#include <ranges>
#include <vector>

template <typename DataType> class ItemArray {
public:
  ItemArray(DataType *data, size_t size) : data(data), size(size) {};
  DataType *data;
  const size_t size;
  auto begin() const { return data; }
  auto end() const { return data + size; }

  auto rbegin() const { return std::reverse_iterator(begin()); }
  auto rend() const { return std::reverse_iterator(end()); }

  DataType &operator[](size_t id) const { return data[id]; }
};

template <typename DataType>
class OrderedItemArray : public ItemArray<DataType> {
public:
  using iterator = OrderedIterator<DataType>;

  OrderedItemArray(const ItemArray<DataType> &array, bool reversed)
      : ItemArray<DataType>(array), reversed(reversed) {}
  iterator begin() const {
    if (reversed)
      return {this->data + this->size - 1, -1};

    return {this->data, +1};
  }
  iterator end() const {
    if (reversed)
      return {this->data - 1, -1}; // sentinel

    return {this->data + this->size, +1};
  }
  DataType &operator[](size_t id) const {
    if (reversed)
      return this->data[this->size - id - 1];
    return this->data[id];
  }
  bool reversed;
};

template <ItemType itemType, typename DataType> class PerItemArray {
public:
  PerItemArray() = default;
  PerItemArray(std::vector<size_t> offsets,
               std::vector<std::remove_const_t<DataType>> data)
      : offsets(offsets), data(data) {};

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

  ItemArray<DataType> operator[](ItemIdT<itemType> row_idx) {
    DataType *ptr = &data[offsets[row_idx]];
    size_t size = offsets[row_idx + 1] - offsets[row_idx];
    return ItemArray<DataType>(ptr, size);
  }
};

template <typename DataType>
using CellArray = PerItemArray<ItemType::cell, DataType>;

template <typename DataType>
using FaceArray = PerItemArray<ItemType::face, DataType>;

template <typename DataType>
using NodeArray = PerItemArray<ItemType::node, DataType>;
