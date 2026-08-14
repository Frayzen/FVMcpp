#pragma once

#include "equation/ast/ast.hpp"
#include <functional>
#include <ostream>

class ASTSet : public AST {
public:
  const ASTIndex sourceIndex;
  const ASTIndex createdIndex;
  ASTSet(const ASTIndex &sourceIndex, ASTLocation type)
      : sourceIndex(sourceIndex), createdIndex(ASTIndex(type)) {};

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSet(src: " << sourceIndex << " | create: " << createdIndex
              << ")";
  }
};

class ASTSum : public AST {
public:
  const std::shared_ptr<ASTSet> set;
  const ASTIndex &createdIndex;
  ASTSum(std::shared_ptr<ASTSet> sumSet,
         std::function<ASTPtr(const ASTIndex &)> inner)
      : set(sumSet), createdIndex(set->createdIndex) {
    children.push_back(inner(set->createdIndex));
  }

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSum(set: " << *set << ")";
  }
};

ASTPtr sumCells(const ASTIndex &index,
                std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationCell);
  return std::make_shared<ASTSum>(set, inner);
}
ASTPtr sumFaces(const ASTIndex &index,
                std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationFace);
  return std::make_shared<ASTSum>(set, inner);
}
ASTPtr sumNodes(const ASTIndex &index,
                std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationNode);
  return std::make_shared<ASTSum>(set, inner);
}
