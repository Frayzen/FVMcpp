#pragma once
#include "pde/rpn_node.hpp"
#include <vector>

struct FootprintTracker {
  int rows;
  int cols;
  FVMLocation location;

  size_t getMemoryCost() const {
    size_t base_size = static_cast<size_t>(rows) * cols;
    if (location == FVMLocation::FaceCenter) {
      return base_size * 3; // Triangles multiplier
    }
    return base_size;
  }
};

size_t computeMaxTemporaryStorage(const std::vector<RPNNode> &rpn_nodes);

int getUnkownSize(std::vector<RPNNode> rpn);
