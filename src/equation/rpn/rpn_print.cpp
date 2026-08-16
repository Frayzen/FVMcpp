#include "rpn_print.hpp"
#include <sstream>
#include <stack>

std::string toString(const RPNNode &node) {
  std::ostringstream oss;
  switch (node.type) {
  case RPNTypeScalar:
    oss << "Scalar (" << node.data.scalar << ")";
    break;
  case RPNTypeMul:
    oss << "*";
    break;
  case RPNTypePlus:
    oss << "+";
    break;
  case RPNTypeSum:
    oss << "Sum (index: " << node.data.dataSum.indexRef
        << " | loc: " << node.data.dataSum.location << ")";
    break;
  case RPNTypeUnknown:
    oss << "Unknown (index: " << node.data.dataUnknown.indexRef
        << " | id: " << node.data.dataUnknown.unknownId << ")";
    break;
  }
  return oss.str();
}

std::shared_ptr<RPNTreeNode> buildTree(const RPN &rpn) {
  std::stack<std::shared_ptr<RPNTreeNode>> stack;

  for (const auto &n : rpn.nodes) {
    int a = arity(n.type);
    auto treeNode = std::make_shared<RPNTreeNode>();
    treeNode->node = &n;

    if (a > static_cast<int>(stack.size()))
      throw std::runtime_error("malformed RPN: not enough operands for " +
                               toString(n));

    // pop operands in reverse so children end up left-to-right
    std::vector<std::shared_ptr<RPNTreeNode>> operands(a);
    for (int i = a - 1; i >= 0; --i) {
      operands[i] = stack.top();
      stack.pop();
    }
    treeNode->children = std::move(operands);
    stack.push(treeNode);
  }

  if (stack.size() != 1)
    throw std::runtime_error("malformed RPN: leftover operands (" +
                             std::to_string(stack.size()) + ")");
  return stack.top();
}

void printTree(std::ostream &os, const std::shared_ptr<RPNTreeNode> &n,
               const std::string &prefix) {
  os << toString(*n->node);
  for (size_t i = 0; i < n->children.size(); ++i) {
    bool isLast = (i == n->children.size() - 1);
    os << "\n" << prefix << (isLast ? "└── " : "├── ");
    printTree(os, n->children[i], prefix + (isLast ? "    " : "│   "));
  }
}

std::ostream &operator<<(std::ostream &os, const RPN &rpn) {
  auto tree = buildTree(rpn);
  printTree(os, tree);
  return os;
}
