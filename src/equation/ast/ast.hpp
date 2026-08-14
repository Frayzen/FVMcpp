#pragma once

#include <cassert>
#include <cstdint>
#include <memory>
#include <ostream>
#include <vector>
class AST;
using ASTPtr = std::shared_ptr<AST>;

class AST {
protected:
  std::vector<ASTPtr> children;

  virtual std::ostream &print(std::ostream &os) const = 0;

  // Main printing method
  std::ostream &printTree(std::ostream &os,
                          const std::string &prefix = "") const {
    // Print current node
    print(os);

    // Print children with tree structure
    for (size_t i = 0; i < children.size(); ++i) {
      bool isLastChild = (i == children.size() - 1);

      // Print connector
      os << "\n" << prefix;
      os << (isLastChild ? "└── " : "├── ");

      // Recursively print child with proper indentation
      std::string extension = prefix + (isLastChild ? "    " : "│   ");
      children[i]->printTree(os, extension);
    }

    return os;
  }

  friend std::ostream &operator<<(std::ostream &os, const AST &ast) {
    return ast.printTree(os);
  }

public:
  std::vector<ASTPtr> &getChildren() { return children; }
  const std::vector<ASTPtr> &getChildren() const { return children; }

  // Bottom-up rewrite: transform children first, then let `rule` possibly
  // replace the current node. `rule` returns either the same node (no
  // change) or a brand-new subtree.
  template <typename Rule> static ASTPtr transform(ASTPtr node, Rule &&rule) {
    for (auto &child : node->children)
      child = transform(std::move(child), rule);
    return rule(std::move(node));
  }

  // // ---- DFS (pre-order): visit node BEFORE its children ----
  // // Visitor signature: void(const AST&) or bool(const AST&) to allow early
  // stop template <typename Visitor> void dfsPreOrder(Visitor &&visit) const {
  //   if constexpr (std::is_invocable_r_v<bool, Visitor, const AST &>) {
  //     if (!visit(*this))
  //       return; // visitor returns false -> stop this branch
  //   } else {
  //     visit(*this);
  //   }
  //   for (auto &child : children)
  //     child->dfsPreOrder(std::forward<Visitor>(visit));
  // }

  // // ---- DFS (post-order): visit node AFTER its children ----
  // template <typename Visitor> void dfsPostOrder(Visitor &&visit) const {
  //   for (auto &child : children)
  //     child->dfsPostOrder(std::forward<Visitor>(visit));
  //   visit(*this);
  // }

  // // ---- BFS: level by level ----
  // template <typename Visitor> void bfs(Visitor &&visit) const {
  //   std::queue<const AST *> q;
  //   q.push(this);
  //   while (!q.empty()) {
  //     const AST *node = q.front();
  //     q.pop();
  //     if constexpr (std::is_invocable_r_v<bool, Visitor, const AST &>) {
  //       if (!visit(*node))
  //         continue; // false -> skip enqueuing children
  //     } else {
  //       visit(*node);
  //     }
  //     for (auto &child : node->children)
  //       q.push(child.get());
  //   }
  // }
};

enum ASTLocation {
  ASTLocationNode,
  ASTLocationCell,
  ASTLocationFace,
};

inline std::ostream &operator<<(std::ostream &os, const ASTLocation &loc) {
  switch (loc) {
  case ASTLocationNode:
    return os << "Node";
  case ASTLocationCell:
    return os << "Cell";
  case ASTLocationFace:
    return os << "Face";
  }
  return os;
}

class ASTIndex : public AST {
public:
  const uint8_t value;
  const ASTLocation type;
  static uint8_t nextIndex;
  ASTIndex(ASTLocation type) : value(nextIndex++), type(type) {}
  friend class AST;
  friend class PDE;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTIndex(" << (size_t)value << " at " << type << ")";
  }
};
inline uint8_t ASTIndex::nextIndex = 0;
