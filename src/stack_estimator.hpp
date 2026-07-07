#pragma once
#include "rpn_node.hpp"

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

size_t computeMaxTemporaryStorage(const std::vector<RPNNode> &rpn_nodes) {
  std::vector<FootprintTracker> stack;
  size_t current_temp_storage = 0;
  size_t peak_temp_storage = 0;

  for (const auto &node : rpn_nodes) {
    if (node.type == OpType::Variable || node.type == OpType::Constant ||
        node.type == OpType::Matrix) {
      FootprintTracker item{node.rows, node.cols, node.location};
      current_temp_storage += item.getMemoryCost();
      stack.push_back(item);
    } else if (node.type == OpType::Grad || node.type == OpType::Div) {
      if (stack.empty())
        continue;
      FootprintTracker top = stack.back();
      stack.pop_back();
      current_temp_storage -= top.getMemoryCost();

      // Grad: Scalar (1x1) -> Vector (Dim x 1)
      // Div: Vector (Dim x 1) -> Scalar (1x1)
      int next_r = (node.type == OpType::Grad) ? node.rows : 1;
      int next_c = (node.type == OpType::Grad) ? node.cols : 1;

      FootprintTracker result{next_r, next_c, node.location};
      current_temp_storage += result.getMemoryCost();
      stack.push_back(result);
    } else if (node.type == OpType::Multiply || node.type == OpType::Add ||
               node.type == OpType::Dot) {
      if (stack.size() < 2)
        continue;
      FootprintTracker right = stack.back();
      stack.pop_back();
      FootprintTracker left = stack.back();
      stack.pop_back();
      current_temp_storage -= (left.getMemoryCost() + right.getMemoryCost());

      int res_r = 1, res_c = 1;
      if (node.type == OpType::Add) {
        res_r = left.rows;
        res_c = left.cols;
      } else if (node.type == OpType::Multiply) {
        res_r = left.rows;
        res_c = right.cols;
      }

      FootprintTracker result{res_r, res_c, node.location};
      current_temp_storage += result.getMemoryCost();
      stack.push_back(result);
    }
    if (current_temp_storage > peak_temp_storage) {
      peak_temp_storage = current_temp_storage;
    }
  }
  return peak_temp_storage;
}
