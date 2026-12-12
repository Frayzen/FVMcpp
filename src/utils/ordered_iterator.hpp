#pragma once
#include "utils/memory.hpp"
#include <iterator>

// Goes through a view forwards (step 1) or backwards (step -1). The position of
// the end of a backwards iteration is -1.
template <typename T> class OrderedIterator {
public:
  using iterator_category = std::bidirectional_iterator_tag;
  using value_type = T;
  using difference_type = std::ptrdiff_t;
  using pointer = T *;
  using reference = T &;

  OrderedIterator(HostView<T *> view, int position, int step)
      : view(view), cur(position), step_(step) {}

  reference operator*() const { return view(cur); }
  pointer operator->() const { return &view(cur); }

  OrderedIterator &operator++() {
    cur += step_;
    return *this;
  }

  OrderedIterator operator++(int) {
    auto tmp = *this;
    ++(*this);
    return tmp;
  }

  OrderedIterator &operator--() {
    cur -= step_;
    return *this;
  }

  OrderedIterator operator--(int) {
    auto tmp = *this;
    --(*this);
    return tmp;
  }

  friend bool operator==(const OrderedIterator &a, const OrderedIterator &b) {
    return a.view == b.view && a.cur == b.cur;
  }

  friend bool operator!=(const OrderedIterator &a, const OrderedIterator &b) {
    return !(a == b);
  }

private:
  HostView<T *> view;
  int cur;
  int step_; // +1 or -1
};
