#pragma once
class Dimension {
private:
  enum Value : char {
    d_one = 1,
    d_two = 2,
    d_three = 3,
  };
  Value val;

public:
  Dimension(int v) : val(static_cast<Value>(v)) {}

  operator int() const { return static_cast<int>(val); }

  static const Dimension one;
  static const Dimension two;
  static const Dimension three;
};
