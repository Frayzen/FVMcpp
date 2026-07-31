#include "stack_estimator.hpp"
#include <cassert>

int getUnkownSize(std::vector<RPNNode> rpn) {
  ssize_t res = -1;
  for (auto node : rpn) {
    if (node.type == OpType::Unknown) {
      assert(node.cols == 1);
      if (res == -1)
        res = node.rows;
      assert((size_t)res == node.rows);
    }
  }
  assert(res != -1);
  return res;
}

size_t computeMaxTemporaryStorage(const std::vector<RPNNode> &rpn_nodes) {
  std::vector<FootprintTracker> stack;
  size_t current_temp_storage = 0;
  size_t peak_temp_storage = 0;

  for (const auto &node : rpn_nodes) {
    if (node.type == OpType::Unknown || node.type == OpType::Constant ||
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
      size_t next_r = (node.type == OpType::Grad) ? node.rows : 1;
      size_t next_c = (node.type == OpType::Grad) ? node.cols : 1;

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

      size_t res_r = 1;
      size_t res_c = 1;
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
