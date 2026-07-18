#pragma once
#include "utils/ordered_iterator.hpp"
#include <cstddef>
#include <iterator>

template <typename DataType> class ItemValues {
public:
  ItemValues(Kokkos::View<DataType *> view)
      : data(view.data()), size(view.size()) {};
  ItemValues(DataType *data, size_t size) : data(data), size(size) {};
  DataType *data;
  const size_t size;
  auto begin() const { return data; }
  auto end() const { return data + size; }

  auto rbegin() const { return std::reverse_iterator(begin()); }
  auto rend() const { return std::reverse_iterator(end()); }

  DataType &operator[](size_t id) const { return data[id]; }
};

template <typename DataType>
class OrderedItemValues : public ItemValues<DataType> {
public:
  using iterator = OrderedIterator<DataType>;

  OrderedItemValues(const ItemValues<DataType> &array, bool reversed)
      : ItemValues<DataType>(array), reversed(reversed) {}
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
