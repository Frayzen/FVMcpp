#pragma once

#include "mesh/dimension.hpp"
#include <cassert>
#include <cmath>
#include <ostream>

class Coord {
  friend class Geometry;
  friend std::ostream &operator<<(std::ostream &os, const Coord &coord);

private:
  Dimension dimension;
  const double *data;
  Coord(const double *data, Dimension dimension)
      : dimension(dimension), data(data) {}

public:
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

  Coord operator+(const Coord &other) const {
    assert(other.dimension == dimension);
    double *result = new double[dimension];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] + other.data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator-(const Coord &other) const {
    assert(other.dimension == dimension);
    double *result = new double[dimension];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] - other.data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator-() const {
    double *result = new double[dimension];
    for (int i = 0; i < dimension; i++) {
      result[i] = -data[i];
    }
    return Coord(result, dimension);
  }

  Coord operator*(double scalar) const {
    double *result = new double[dimension];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] * scalar;
    }
    return Coord(result, dimension);
  }

  Coord operator/(double scalar) const {
    assert(scalar != 0);
    double *result = new double[dimension];
    for (int i = 0; i < dimension; i++) {
      result[i] = data[i] / scalar;
    }
    return Coord(result, dimension);
  }

  Coord &operator+=(const Coord &other) {
    assert(other.dimension == dimension);
    return *this;
  }
};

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
