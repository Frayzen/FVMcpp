#pragma once
#include <Kokkos_Core.hpp>
#include <iterator>

template <typename T> class OrderedIterator {
public:
  using iterator_category = std::bidirectional_iterator_tag;
  using value_type = T;
  using difference_type = std::ptrdiff_t;
  using pointer = T *;
  using reference = T &;

  OrderedIterator(Kokkos::View<T *> view, int step)
      : view(view), cur(0), step_(step) {}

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
    return a.view == b.view;
  }

  friend bool operator!=(const OrderedIterator &a, const OrderedIterator &b) {
    return !(a == b);
  }

private:
  Kokkos::View<T *> view;
  int cur;
  int step_; // +1 or -1
};
