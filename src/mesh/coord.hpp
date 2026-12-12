#pragma once

#include "mesh/dimension.hpp"
#include "mesh/mesh_items/item_values.hpp"
#include "utils/memory.hpp"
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

  KOKKOS_FUNCTION Coord(const Coord &other) : dimension(other.dimension) {
    for (int i = 0; i < 3; i++)
      data[i] = other.data[i];
  }

  Coord(HostView<double *> view) : data{}, dimension(view.extent(0)) {
    data[0] = view(0);
    if (view.extent(0) > 1)
      data[1] = view(1);
    if (view.extent(0) > 2)
      data[2] = view(2);
  }

  Coord(ItemValues<double> items) : Coord(items.view) {}

  KOKKOS_FUNCTION Coord(double v[3], Dimension dim) : dimension(dim) {
    for (int i = 0; i < 3; i++)
      data[i] = v[i];
  }
  KOKKOS_FUNCTION Coord(Dimension dim) : dimension(dim) {
    data[0] = 0;
    data[1] = 0;
    data[2] = 0;
  }

  KOKKOS_FUNCTION double length() const {
    double res = 0;
    for (int d = 0; d < dimension; d++)
      res += (data[d] * data[d]);
    return Kokkos::sqrt(res);
  }

  KOKKOS_FUNCTION double &x() { return data[0]; }
  KOKKOS_FUNCTION double &y() {
    KOKKOS_ASSERT(dimension > 1);
    return data[1];
  }
  KOKKOS_FUNCTION double &z() {
    KOKKOS_ASSERT(dimension > 2);
    return data[2];
  }

  KOKKOS_FUNCTION double x() const { return data[0]; }
  KOKKOS_FUNCTION double y() const {
    KOKKOS_ASSERT(dimension > 1);
    return data[1];
  }
  KOKKOS_FUNCTION double z() const {
    KOKKOS_ASSERT(dimension > 2);
    return data[2];
  }

  KOKKOS_FUNCTION double distance(const Coord &other) const {
    KOKKOS_ASSERT(other.dimension == dimension);
    double r = 0;
    for (int i = 0; i < dimension; i++) {
      auto v = (data[i] - other.data[i]);
      r += v * v;
    }
    return Kokkos::sqrt(r);
  }
  KOKKOS_FUNCTION Coord &operator=(const Coord &other) {
    KOKKOS_ASSERT(other.dimension == dimension);
    for (int i = 0; i < 3; i++)
      data[i] = other.data[i];
    return *this;
  }

  KOKKOS_FUNCTION double &operator[](const Dimension id) {
    KOKKOS_ASSERT(id < dimension);
    return data[id];
  }

  KOKKOS_FUNCTION const double &operator[](const Dimension id) const {
    KOKKOS_ASSERT(id < dimension);
    return data[id];
  }

  KOKKOS_FUNCTION double &operator[](const size_t id) {
    KOKKOS_ASSERT(id < static_cast<size_t>(dimension));
    return data[id];
  }

  KOKKOS_FUNCTION const double &operator[](const size_t id) const {
    KOKKOS_ASSERT(id < static_cast<size_t>(dimension));
    return data[id];
  }

  KOKKOS_FUNCTION Coord operator+(const Coord &other) const {
    KOKKOS_ASSERT(other.dimension == dimension);
    double result[3] = {0, 0, 0};
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] + other.data[i];
    }
    return Coord(result, dimension);
  }

  KOKKOS_FUNCTION Coord operator-(const Coord &other) const {
    KOKKOS_ASSERT(other.dimension == dimension);
    double result[3] = {0, 0, 0};
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] - other.data[i];
    }
    return Coord(result, dimension);
  }

  KOKKOS_FUNCTION Coord operator-() const {
    double result[3] = {0, 0, 0};
    for (int i = 0; i < dimension; i++) {
      result[i] = -data[i];
    }
    return Coord(result, dimension);
  }

  KOKKOS_FUNCTION Coord operator*(double scalar) const {
    double result[3] = {0, 0, 0};
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] * scalar;
    }
    return Coord(result, dimension);
  }

  KOKKOS_FUNCTION Coord operator/(double scalar) const {
    KOKKOS_ASSERT(scalar != 0);
    double result[3] = {0, 0, 0};
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] / scalar;
    }
    return Coord(result, dimension);
  }

  KOKKOS_FUNCTION Coord &operator+=(const Coord &other) {
    KOKKOS_ASSERT(other.dimension == dimension);
    for (int i = 0; i < dimension; i++) {
      data[i] += other[i];
    }
    return *this;
  }

  KOKKOS_FUNCTION Coord &operator*=(double scalar) {
    for (int i = 0; i < dimension; i++) {
      data[i] *= scalar;
    }
    return *this;
  }

  KOKKOS_FUNCTION Coord &operator/=(double scalar) {
    KOKKOS_ASSERT(scalar != 0);
    for (int i = 0; i < dimension; i++) {
      data[i] /= scalar;
    }
    return *this;
  }

  KOKKOS_FUNCTION Coord normalized() const { return (*this) / length(); }
};

KOKKOS_INLINE_FUNCTION double dot(const Coord &a, const Coord &b) {
  KOKKOS_ASSERT(a.dimension == b.dimension);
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
    if (d + 1 != coord.dimension)
      os << ", ";
  }
  os << "]";
  return os;
}
