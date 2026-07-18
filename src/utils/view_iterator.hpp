#pragma once
#include <iterator>

template <class View> class ViewIterator {
public:
  using iterator_concept = std::random_access_iterator_tag;
  using iterator_category = std::random_access_iterator_tag;
  using value_type = typename View::value_type;
  using difference_type = std::ptrdiff_t;
  using reference = typename View::reference_type;

  ViewIterator() = default;
  ViewIterator(View view, std::size_t i) : view_(view), i_(i) {}

  reference operator*() const { return view_(i_); }

  ViewIterator &operator++() {
    ++i_;
    return *this;
  }
  ViewIterator operator++(int) {
    auto t = *this;
    ++*this;
    return t;
  }

  ViewIterator &operator--() {
    --i_;
    return *this;
  }
  ViewIterator operator--(int) {
    auto t = *this;
    --*this;
    return t;
  }

  friend bool operator==(const ViewIterator &a, const ViewIterator &b) {
    return a.i_ == b.i_ && a.view_.data() == b.view_.data();
  }

private:
  View view_;
  std::size_t i_;
};
