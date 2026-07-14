#pragma once
enum Dimension : char {
  one = 1,
  two = 2,
  three = 3,
};

constexpr Dimension toDimension(int val) { return static_cast<Dimension>(val); }
