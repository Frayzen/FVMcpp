#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/ast_function.hpp"
#include <functional>
#include <memory>
#include <ostream>

class ASTSet : public AST {
public:
  const ASTIndex sourceIndex;
  const ASTIndex createdIndex;
  ASTSet(const ASTIndex &sourceIndex, Location type)
      : sourceIndex(sourceIndex), createdIndex(ASTIndex(type)) {};

  ASTSet(const ASTIndex sourceIndex, const ASTIndex createdIndex)
      : sourceIndex(sourceIndex), createdIndex(createdIndex) {};

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSet(src: " << sourceIndex << " | create: " << createdIndex
              << ")";
  }

  ASTPtr copy() const override;

  RPN makeRPN() const override {
    assert(false && "Cannot make ASTSet RPN");
    return RPN{};
  }
};

class ASTSum : public ASTFunction {
public:
  const std::shared_ptr<ASTSet> set;
  ASTSum(std::shared_ptr<ASTSet> sumSet,
         std::function<ASTPtr(const ASTIndex &)> inner)
      : set(sumSet) {
    children.push_back(inner(set->createdIndex));
  }

  ASTSum(std::shared_ptr<ASTSet> sumSet) : set(sumSet) {}

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSum(set: " << *set << ")";
  }

  ASTPtr copy() const override;

  RPN makeRPN() const override {
    auto childRpn = children[0]->makeRPN();
    RPNDataSumBegin dataSumBegin{
        .sourceIndexRef = set->sourceIndex.value,
        .createIndex = set->createdIndex.value,
        .location = set->createdIndex.location,
    };
    RPNDataSumEnd dataSumEnd{
        .createIndex = dataSumBegin.createIndex,
        .amountChildren = childRpn.nodes.size() + 1,
    };
    RPN res = RPNNode(RPNTypeSumBegin, RPNData{.dataSumBegin = dataSumBegin});
    res.append(childRpn);
    res.append(RPNNode(RPNTypeSumEnd, RPNData{.dataSumEnd = dataSumEnd}));
    return res;
  }
};

inline ASTPtr sumCells(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, LocationCell);
  return std::make_shared<ASTSum>(set, inner);
}
inline ASTPtr sumFaces(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, LocationFace);
  return std::make_shared<ASTSum>(set, inner);
}
inline ASTPtr sumNodes(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, LocationNode);
  return std::make_shared<ASTSum>(set, inner);
}
