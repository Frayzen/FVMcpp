#pragma once

#include "equation/rpn/rpn_node.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <vector>

struct RPNTreeNode {
  RPNNode *node;
  std::vector<std::shared_ptr<RPNTreeNode>> children;
};

struct RPN {
  std::vector<RPNNode> nodes;

  std::vector<std::shared_ptr<RPNTreeNode>> buildTrees();

  RPN(RPNNode node) : nodes() { nodes.push_back(node); }
  RPN() : nodes() {}

  void append(const RPN &other);
};

std::ostream &operator<<(std::ostream &os, RPN &rpn);

void updateRPNIds(RPN &rpn);

Kokkos::View<RPNNode *> linearize(std::vector<RPN> rpns);
