#pragma once
#include "kmock/view.hpp"
#include <iterator>

template <typename T> class OrderedIterator {
public:
  using iterator_category = std::bidirectional_iterator_tag;
  using value_type = T;
  using difference_type = std::ptrdiff_t;
  using pointer = T *;
  using reference = T &;

  OrderedIterator(pointer ptr, int step) : ptr_(ptr), step_(step) {}

  reference operator*() const { return *ptr_; }
  pointer operator->() const { return ptr_; }

  OrderedIterator &operator++() {
    ptr_ += step_;
    return *this;
  }

  OrderedIterator operator++(int) {
    auto tmp = *this;
    ++(*this);
    return tmp;
  }

  OrderedIterator &operator--() {
    ptr_ -= step_;
    return *this;
  }

  OrderedIterator operator--(int) {
    auto tmp = *this;
    --(*this);
    return tmp;
  }

  friend bool operator==(const OrderedIterator &a, const OrderedIterator &b) {
    return a.ptr_ == b.ptr_;
  }

  friend bool operator!=(const OrderedIterator &a, const OrderedIterator &b) {
    return !(a == b);
  }

private:
  pointer ptr_;
  int step_; // +1 or -1
};
