#include "rpn.hpp"
#include "equation/rpn/rpn.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <iostream>
#include <map>
#include <sstream>
#include <stack>

void RPN::append(const RPN &other) {
  for (auto c : other.nodes) {
    if (c.type == RPNTypeField)
      c.data.dataField.fieldId += fields.size();
    nodes.push_back(c);
  }
  fields.insert(fields.end(), other.fields.begin(), other.fields.end());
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
    oss << "Sum Begin (create: " << (size_t)node.data.dataSumBegin.createSlot
        << " | loc: " << node.data.dataSumBegin.location
        << " | source: " << (size_t)node.data.dataSumBegin.sourceSlot;
    if (node.data.dataSumBegin.isAcrossFace)
      oss << " | across: " << (size_t)node.data.dataSumBegin.faceSlot;
    oss << ")";
    break;
  case RPNTypeSumEnd:
    oss << "Sum End (create: " << (size_t)node.data.dataSumEnd.createSlot
        << " | amountChildren " << (size_t)node.data.dataSumEnd.amountChildren
        << ")";
    break;
  case RPNTypeUnknown:
    oss << "Unknown (index: " << (size_t)node.data.dataUnknown.indexSlot
        << " | row: " << node.data.dataUnknown.unknownRow << ")";
    break;
  case RPNTypeMeshVolume:
    oss << "MeshVolume (index: " << (size_t)node.data.indexSlot << ")";
    break;
  case RPNTypeMeshNormal:
    oss << "MeshNormal (cell: " << (size_t)node.data.dataNormal.cellSlot
        << " | other: " << (size_t)node.data.dataNormal.otherSlot
        << " | component: " << (size_t)node.data.dataNormal.component << ")";
    break;
  case RPNTypeMeshDistance:
    oss << "MeshDistance (cell: " << (size_t)node.data.dataDistance.cellSlot
        << " | face: " << (size_t)node.data.dataDistance.faceSlot << ")";
    break;
  case RPNTypeMeshPosition:
    oss << "MeshPosition (index: " << (size_t)node.data.dataPosition.indexSlot
        << " | component: " << (size_t)node.data.dataPosition.component << ")";
    break;
  case RPNTypeField:
    oss << "Field (id: " << node.data.dataField.fieldId
        << " | index: " << (size_t)node.data.dataField.indexSlot
        << " | row: " << node.data.dataField.row << ")";
    break;
  case RPNTypeInverse:
    oss << "Inverse";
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

static void updateRPNTreeIds(RPNTreeNode &tree,
                             std::map<IndexSlot, IndexSlot> &oldToNewId,
                             IndexSlot curIndex = 0) {
  if (tree.node->type == RPNTypeSumEnd) {
    curIndex++;
    auto &data = tree.node->data.dataSumEnd;
    oldToNewId[data.createSlot] = curIndex;
    data.createSlot = curIndex;
  }
  if (tree.node->type == RPNTypeSumBegin) {
    RPNDataSumBegin &data = tree.node->data.dataSumBegin;
    data.sourceSlot = oldToNewId.at(data.sourceSlot);
    data.createSlot = oldToNewId.at(data.createSlot);
    if (data.isAcrossFace)
      data.faceSlot = oldToNewId.at(data.faceSlot);
  }
  if (tree.node->type == RPNTypeUnknown) {
    auto &data = tree.node->data.dataUnknown;
    data.indexSlot = oldToNewId.at(data.indexSlot);
  }
  if (tree.node->type == RPNTypeMeshVolume)
    tree.node->data.indexSlot = oldToNewId.at(tree.node->data.indexSlot);
  if (tree.node->type == RPNTypeMeshNormal) {
    auto &data = tree.node->data.dataNormal;
    data.cellSlot = oldToNewId.at(data.cellSlot);
    data.otherSlot = oldToNewId.at(data.otherSlot);
  }
  if (tree.node->type == RPNTypeMeshDistance) {
    auto &data = tree.node->data.dataDistance;
    data.cellSlot = oldToNewId.at(data.cellSlot);
    data.faceSlot = oldToNewId.at(data.faceSlot);
  }
  if (tree.node->type == RPNTypeMeshPosition) {
    auto &data = tree.node->data.dataPosition;
    data.indexSlot = oldToNewId.at(data.indexSlot);
  }
  if (tree.node->type == RPNTypeField) {
    auto &data = tree.node->data.dataField;
    data.indexSlot = oldToNewId.at(data.indexSlot);
  }
  for (auto c : tree.children) {
    updateRPNTreeIds(*c, oldToNewId, curIndex);
  }
}

void updateRPNIds(RPN &rpn, IndexSlot rootSlot) {
  for (auto tree : rpn.buildTrees()) {
    std::map<IndexSlot, IndexSlot> oldToNewId{{rootSlot, 0}};
    updateRPNTreeIds(*tree, oldToNewId);
  }
}

RPN linearize(const std::vector<RPN> &rpns) {
  RPN res;
  for (const RPN &rpn : rpns) {
    res.append(rpn);
    res.append(RPNNode(RPNTypeNewRow));
  }
  return res;
}
