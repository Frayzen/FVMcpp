#pragma once

#include "equation/ast/ast.hpp"
#include <functional>
#include <memory>
#include <ostream>

class ASTSet : public AST {
public:
  const ASTIndex sourceIndex;
  const ASTIndex createdIndex;
  ASTSet(const ASTIndex &sourceIndex, ASTLocation type)
      : sourceIndex(sourceIndex), createdIndex(ASTIndex(type)) {};

  ASTSet(const ASTIndex sourceIndex, const ASTIndex createdIndex)
      : sourceIndex(sourceIndex), createdIndex(createdIndex) {};

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTSet(src: " << sourceIndex << " | create: " << createdIndex
              << ")";
  }

  ASTPtr copy() const override;
};

class ASTSum : public AST {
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

  ASTPtr leftMultiplyWithMat(ASTMatrix &left) override;

  ASTPtr additionMat(ASTMatrix &mat) override;
};

inline ASTPtr sumCells(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationCell);
  return std::make_shared<ASTSum>(set, inner);
}
inline ASTPtr sumFaces(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationFace);
  return std::make_shared<ASTSum>(set, inner);
}
inline ASTPtr sumNodes(const ASTIndex &index,
                       std::function<ASTPtr(const ASTIndex &)> inner) {
  auto set = std::make_shared<ASTSet>(index, ASTLocationNode);
  return std::make_shared<ASTSum>(set, inner);
}
