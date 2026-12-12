#pragma once
#include "utils/memory.hpp"
#include "utils/ordered_iterator.hpp"
#include "utils/view_iterator.hpp"
#include <cstddef>

template <typename DataType> class ItemValues {
public:
  ItemValues(HostView<DataType *> view) : view(view), size(view.size()) {};
  using view_type = HostView<DataType *>;
  using iterator = ViewIterator<view_type>;

  view_type view;
  size_t size;

  iterator begin() const { return {view, 0}; }
  iterator end() const { return {view, size}; }

  auto rbegin() const { return std::reverse_iterator(begin()); }
  auto rend() const { return std::reverse_iterator(end()); }

  DataType &operator[](size_t id) const { return view(id); }
};

template <typename DataType>
class OrderedItemValues : public ItemValues<DataType> {
public:
  using iterator = OrderedIterator<DataType>;

  OrderedItemValues(const ItemValues<DataType> &array, bool reversed)
      : ItemValues<DataType>(array), reversed(reversed) {}
  iterator begin() const {
    if (reversed)
      return {this->view, static_cast<int>(this->size) - 1, -1};
    return {this->view, 0, +1};
  }
  iterator end() const {
    if (reversed)
      return {this->view, -1, -1};
    return {this->view, static_cast<int>(this->size), +1};
  }
  DataType &operator[](size_t id) const {
    if (reversed)
      return this->view(this->size - id - 1);
    return this->view(id);
  }
  bool reversed;
};
