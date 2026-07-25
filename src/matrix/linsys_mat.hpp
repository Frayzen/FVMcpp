#include <cassert>
#include <cstdint>
#include <vector>

class LinearSystemMatrix {
private:
  std::vector<double> values;
  std::vector<uint32_t> rows;
  std::vector<uint32_t> cols;

public:
  LinearSystemMatrix(size_t nbValues)
      : values(nbValues), rows(nbValues), cols(nbValues) {};

  LinearSystemMatrix(size_t nbUnkown, size_t coeffPerUnkown)
      : LinearSystemMatrix(nbUnkown * coeffPerUnkown) {}

  void set(size_t id, double value, uint32_t row, uint32_t col) {
    assert(id < values.size());
    values[id] = value;
    rows[id] = row;
    cols[id] = col;
  }

  const double &get(size_t id) const { return values[id]; }
};
