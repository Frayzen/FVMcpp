#pragma once
#include "kmock/view.hpp"
#include "mesh/item_id.hpp"
#include "utils/ordered_iterator.hpp"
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
  PerItemArray(std::vector<size_t> offsets_vec,
               std::vector<std::remove_const_t<DataType>> data_vec)
      : offsets(offsets_vec.size()), data(data_vec.size()) {
    for (size_t i = 0; i < offsets_vec.size(); i++)
      offsets(i) = offsets_vec[i];
    for (size_t i = 0; i < data_vec.size(); i++)
      data(i) = data_vec[i];
  };

  Kokkos::View<size_t *> offsets;
  Kokkos::View<std::remove_const_t<DataType> *> data;

  size_t size() const { return offsets.size() - 1; }

  ItemArray<DataType> operator[](ItemIdT<itemType> row_idx) {
    size_t offset_id = row_idx;
    DataType *ptr = &data(offsets(offset_id));
    size_t size = offsets(offset_id + 1) - offsets(offset_id);
    return ItemArray<DataType>(ptr, size);
  }
};

template <typename DataType>
using CellArray = PerItemArray<ItemType::cell, DataType>;

template <typename DataType>
using FaceArray = PerItemArray<ItemType::face, DataType>;

template <typename DataType>
using NodeArray = PerItemArray<ItemType::node, DataType>;
