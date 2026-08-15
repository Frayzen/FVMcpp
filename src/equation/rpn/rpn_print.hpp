#pragma once

#include "equation/rpn/rpn.hpp"
#include <memory>
#include <vector>

std::string toString(const RPNNode &node);
struct RPNTreeNode {
  const RPNNode *node;
  std::vector<std::shared_ptr<RPNTreeNode>> children;
};
std::shared_ptr<RPNTreeNode> buildTree(const RPN &rpn);
void printTree(std::ostream &os, const std::shared_ptr<RPNTreeNode> &n,
               const std::string &prefix = "");
std::ostream &operator<<(std::ostream &os, const RPN &rpn);
