#include "rpn.hpp"
#include "equation/rpn/rpn.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <iostream>
#include <map>
#include <sstream>
#include <stack>

void RPN::append(const RPN &other) {
  for (auto c : other.nodes)
    nodes.push_back(c);
}

static std::string toString(const RPNNode &node) {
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
  case RPNTypeSumBegin:
    oss << "Sum Begin (create: " << (size_t)node.data.dataSumBegin.createIndex
        << " | loc: " << node.data.dataSumBegin.location
        << " | source: " << (size_t)node.data.dataSumBegin.sourceIndexRef
        << ")";
    break;
  case RPNTypeSumEnd:
    oss << "Sum End (create: " << (size_t)node.data.dataSumEnd.createIndex
        << " | amountChildren " << (size_t)node.data.dataSumEnd.amountChildren
        << ")";
    break;
  case RPNTypeUnknown:
    oss << "Unknown (index: " << (size_t)node.data.dataUnknown.indexRef
        << " | row: " << node.data.dataUnknown.unknownRow << ")";
    break;
  case RPNTypeMeshVolume:
    oss << "MeshVolume (index: " << (size_t)node.data.dataUnknown.indexRef
        << ")";
    break;
  case RPNTypeSin:
    oss << "Sin";
    break;
  case RPNTypeCos:
    oss << "Cos";
    break;
  case RPNTypeContribute:
    oss << "Contribute";
    break;
  case RPNTypeInvalid:
  case RPNTypeNewRow:
    assert(false && "Those RPN should not appear");
    break;
  }
  return oss.str();
}

static void printTree(std::ostream &os, const std::shared_ptr<RPNTreeNode> &n,
                      const std::string &prefix = "") {
  os << toString(*n->node);
  for (size_t i = 0; i < n->children.size(); ++i) {
    bool isLast = (i == n->children.size() - 1);
    os << "\n" << prefix << (isLast ? "└── " : "├── ");
    printTree(os, n->children[i], prefix + (isLast ? "    " : "│   "));
  }
}

std::vector<std::shared_ptr<RPNTreeNode>> RPN::buildTrees() {
  std::stack<std::shared_ptr<RPNTreeNode>> stack;
  for (auto &n : nodes) {
    int a = arity(n.type);
    auto treeNode = std::make_shared<RPNTreeNode>();
    treeNode->node = &n;

    if (a > static_cast<int>(stack.size())) {
      std::cerr << "[STACK CONTENT]" << std::endl;
      while (!stack.empty()) {
        printTree(std::cerr, stack.top());
        stack.pop();
      }
      throw std::runtime_error("malformed RPN: not enough operands for " +
                               toString(n));
    }

    std::vector<std::shared_ptr<RPNTreeNode>> operands(a);
    for (ssize_t i = 0; i < a; i++) {
      operands[i] = stack.top();
      stack.pop();
    }
    treeNode->children = std::move(operands);
    stack.push(treeNode);
  }

  assert(!stack.empty());
  std::vector<std::shared_ptr<RPNTreeNode>> result;
  while (!stack.empty()) {
    result.push_back(stack.top());
    stack.pop();
  }
  return result;
}

std::ostream &operator<<(std::ostream &os, RPN &rpn) {
  // auto &nodes = rpn.nodes;
  // for (size_t i = 0; i < nodes.size(); i++)
  //   std::cout << "[" << i << "]" << toString(nodes[i]) << std::endl;

  auto trees = rpn.buildTrees();
  for (size_t i = 0; i < trees.size(); i++) {
    std::cout << "■\n│" << std::endl;
    std::cout << "│ [TREE " << i << "]\n│ ";
    printTree(os, trees[i], "│ ");
    std::cout << "\n│\n■\n" << std::endl;
  }
  return os;
}

void updateRPNTreeIds(RPNTreeNode &tree, std::map<uint8_t, uint8_t> &oldToNewId,
                      uint8_t curIndex = 0) {
  if (tree.node->type == RPNTypeSumEnd) {
    curIndex++;
    auto &data = tree.node->data.dataSumEnd;
    oldToNewId[data.createIndex] = curIndex;
    data.createIndex = curIndex;
  }
  if (tree.node->type == RPNTypeSumBegin) {
    RPNDataSumBegin &data = tree.node->data.dataSumBegin;
    data.sourceIndexRef = oldToNewId[data.sourceIndexRef];
    data.createIndex = oldToNewId[data.createIndex];
  }
  if (tree.node->type == RPNTypeUnknown) {
    auto &data = tree.node->data.dataUnknown;
    data.indexRef = oldToNewId[data.indexRef];
  }
  for (auto c : tree.children) {
    updateRPNTreeIds(*c, oldToNewId, curIndex);
  }
}

void updateRPNIds(RPN &rpn) {
  for (auto tree : rpn.buildTrees()) {
    std::map<uint8_t, uint8_t> oldToNewId;
    updateRPNTreeIds(*tree, oldToNewId);
  }
}

Kokkos::View<RPNNode *> linearize(std::vector<RPN> rpns) {
  size_t amount = 0;
  for (auto rpn : rpns)
    amount += rpn.nodes.size();
  amount += rpns.size();
  Kokkos::View<RPNNode *> res("rpn_nodes", amount);
  size_t i = 0;
  for (auto rpn : rpns) {
    for (auto node : rpn.nodes) {
      res(i++) = node;
    }
    res(i++) = RPNNode(RPNTypeNewRow);
  }
  assert(i == amount);
  return res;
}
