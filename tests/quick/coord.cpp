#include "mesh/coord.hpp"
#include "utils.hpp"
#include <sstream>

static Coord makeCoord(const std::vector<double> &values) {
  Coord res(Dimension(values.size()));
  for (size_t d = 0; d < values.size(); d++)
    res[d] = values[d];
  return res;
}

TEST_CASE("Arithmetic on coordinates", "[mesh][coord]") {
  const Coord a = makeCoord({1, 2, 3}), b = makeCoord({4, -5, 6});
  checkCoord(a + b, {5, -3, 9});
  checkCoord(a - b, {-3, 7, -3});
  checkCoord(-a, {-1, -2, -3});
  checkCoord(a * 2, {2, 4, 6});
  checkCoord(a / 2, {0.5, 1, 1.5});
  CHECK(dot(a, b) == 12);
  checkCoord(cross(a, b), {27, 6, -13});
  CHECK(dot(cross(a, b), a) == 0);
  CHECK(makeCoord({3, 4}).length() == 5);
  CHECK(makeCoord({1, 1}).distance(makeCoord({4, 5})) == 5);
  checkCoord(makeCoord({3, 4}).normalized(), {0.6, 0.8});
}

TEST_CASE("Coordinates are modified in place", "[mesh][coord]") {
  Coord a = makeCoord({1, 2, 3});
  const Coord b = makeCoord({4, 5, 6});
  a += b;
  checkCoord(a, {5, 7, 9});
  a *= 2;
  checkCoord(a, {10, 14, 18});
  a /= 4;
  checkCoord(a, {2.5, 3.5, 4.5});
  // This used to do nothing
  a = b;
  checkCoord(a, {4, 5, 6});
}

TEST_CASE("Coordinates are read from an array", "[mesh][coord]") {
  for (size_t dimension : {1, 2, 3}) {
    HostView<double *> view("view", dimension);
    std::vector<double> expected;
    for (size_t d = 0; d < dimension; d++) {
      view(d) = 10 + d;
      expected.push_back(10 + d);
    }
    // z used to be ignored
    checkCoord(Coord(view), expected);
  }
}

TEST_CASE("Coordinates are printed", "[mesh][coord]") {
  std::ostringstream res;
  res << makeCoord({1}) << makeCoord({1, 2.5}) << makeCoord({1, 2, 3});
  CHECK(res.str() == "[1][1, 2.5][1, 2, 3]");
}
