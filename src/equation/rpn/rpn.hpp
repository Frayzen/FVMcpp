#pragma once

#include "equation/rpn/rpn_node.hpp"
#include <map>
#include <vector>

struct RPN {
  std::map<size_t, size_t> astToRpnIndex;
  std::vector<RPNNode> nodes;

  RPN(RPNNode node) : nodes() { nodes.push_back(node); }
  RPN() : nodes() {}

  void append(const RPN &other);
};

#include "equation/rpn/rpn_print.hpp"
