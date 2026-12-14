#pragma once

#include <Kokkos_Core.hpp>
#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_values.hpp"
#include <cassert>
#include <cmath>
#include <iostream>
#include <ostream>

class Coord {
  friend class Geometry;
  friend std::ostream &operator<<(std::ostream &os, const Coord &coord);

private:
  double data[3];

public:
  const Dimension dimension;

  Coord(const Coord &other) : dimension(other.dimension) {
    for (int i = 0; i < 3; i++)
      data[i] = other.data[i];
  }

  Coord(Kokkos::View<double *> view) : data{}, dimension(view.extent(0)) {
    data[0] = view(0);
    if (view.extent(0) > 1)
      data[1] = view(1);
    if (view.extent(1) > 2)
      data[2] = view(2);
  }

  Coord(ItemValues<double> items) : Coord(items.view) {}

  Coord(double v[3], Dimension dim) : dimension(dim) {
    for (int i = 0; i < 3; i++)
      data[i] = v[i];
  }
  Coord(Dimension dim) : dimension(dim) {
    data[0] = 0;
    data[1] = 0;
    data[2] = 0;
  }

  double length() const {
    double res = 0;
    for (int d = 0; d < dimension; d++)
      res += (data[d] * data[d]);
    return std::sqrt(res);
  }

  double &x() { return data[0]; }
  double &y() {
    assert(dimension > Dimension::one);
    return data[1];
  }
  double &z() {
    assert(dimension > Dimension::two);
    return data[2];
  }

  double x() const { return data[0]; }
  double y() const {
    assert(dimension > Dimension::one);
    return data[1];
  }
  double z() const {
    assert(dimension > Dimension::two);
    return data[2];
  }

  double distance(const Coord &other) const {
    assert(other.dimension == dimension);
    double r = 0;
    for (int i = 0; i < dimension; i++) {
      auto v = (data[i] - other.data[i]);
      r += v * v;
    }
    return std::sqrt(r);
  }
  Coord operator=(const Coord &other) { return Coord(other); }

  double &operator[](const Dimension id) {
    assert(id < dimension);
    return data[id];
  }

  const double &operator[](const Dimension id) const {
    assert(id < dimension);
    return data[id];
  }

  double &operator[](const size_t id) {
    assert(id < static_cast<size_t>(dimension));
    return data[id];
  }

  const double &operator[](const size_t id) const {
    assert(id < static_cast<size_t>(dimension));
    return data[id];
  }

  Coord operator+(const Coord &other) const {
    assert(other.dimension == dimension);
    double result[3];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] + other.data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator-(const Coord &other) const {
    assert(other.dimension == dimension);
    double result[3];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] - other.data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator-() const {
    double result[3];
    for (int i = 0; i < dimension; i++) {
      result[i] = -data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator*(double scalar) const {
    double result[3];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] * scalar;
    }
    return Coord(result, dimension);
  }

  Coord operator/(double scalar) const {
    assert(scalar != 0);
    double result[3];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] / scalar;
    }
    return Coord(result, dimension);
  }

  Coord &operator+=(const Coord &other) {
    assert(other.dimension == dimension);
    for (int i = 0; i < dimension; i++) {
      data[i] += other[i];
    }
    return *this;
  }

  Coord &operator*=(double scalar) {
    for (int i = 0; i < dimension; i++) {
      data[i] *= scalar;
    }
    return *this;
  }

  Coord &operator/=(double scalar) {
    assert(scalar != 0);
    for (int i = 0; i < dimension; i++) {
      data[i] /= scalar;
    }
    return *this;
  }

  Coord normalized() const { return (*this) / length(); }
};

inline double dot(const Coord &a, const Coord &b) {
  assert(a.dimension == b.dimension);
  double result = 0.0;
  for (int i = 0; i < a.dimension; i++) {
    result += a[i] * b[i];
  }
  return result;
}

inline Coord cross(const Coord &a, const Coord &b) {
  assert(a.dimension == Dimension::three && b.dimension == Dimension::three);
  double result[3];
  result[0] = a.y() * b.z() - a.z() * b.y();
  result[1] = a.z() * b.x() - a.x() * b.z();
  result[2] = a.x() * b.y() - a.y() * b.x();
  return Coord(result, Dimension::three);
}

inline std::ostream &operator<<(std::ostream &os, const Coord &coord) {
  os << "[";
  for (int d = 0; d < coord.dimension; d++) {
    os << coord.data[d];
    if (d != coord.dimension)
      os << ", ";
  }
  os << "]";
  return os;
}
