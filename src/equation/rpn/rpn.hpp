#pragma once

#include "equation/rpn/rpn_node.hpp"
#include "kmock/view.hpp"
#include <memory>
#include <vector>

struct RPNTreeNode {
  RPNNode *node;
  std::vector<std::shared_ptr<RPNTreeNode>> children;
};

// Values (item x row) that are read by an RPN
struct RPNField {
  Kokkos::View<double **> values;
  Location location;
};

struct RPN {
  std::vector<RPNNode> nodes;
  std::vector<RPNField> fields;

  std::vector<std::shared_ptr<RPNTreeNode>> buildTrees();

  RPN(RPNNode node) : nodes() { nodes.push_back(node); }
  RPN() : nodes() {}

  // The ids of the fields used by the other RPN are updated accordingly
  void append(const RPN &other);
};

std::ostream &operator<<(std::ostream &os, RPN &rpn);

// Renumber the indices of the RPN from 0 (the root one) to its nesting depth
void updateRPNIds(RPN &rpn, IndexSlot rootSlot);

// Put every RPN one after the other, separated by a NewRow
RPN linearize(const std::vector<RPN> &rpns);
