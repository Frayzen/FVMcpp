#pragma once
#include <vector>

class CSR {
public:
  std::vector<size_t> offsets;
  std::vector<size_t> indices;

  // Helper to insert a completely new row of connections
  void appendRow(const std::vector<size_t> &row_indices) {
    if (offsets.empty()) {
      offsets.push_back(0);
    }
    indices.insert(indices.end(), row_indices.begin(), row_indices.end());
    offsets.push_back(indices.size());
  }

  // Number of elements/rows stored inside this structure
  size_t size() const { return offsets.empty() ? 0 : offsets.size() - 1; }

  // Raw pointers + size structure for localized/GPU iteration bounds
  struct RowView {
    const size_t *data;
    size_t size;
  };

  // Safely fetch a specific row slice
  RowView getRow(size_t row_idx) const {
    size_t start = offsets[row_idx];
    size_t end = offsets[row_idx + 1];
    return {&indices[start], end - start};
  }
};
