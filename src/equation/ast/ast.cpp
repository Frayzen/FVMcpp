#include "ast.hpp"
#include "equation/ast/ast_values.hpp"

ASTPtr AST::transformDfsPostOrder(Transformer &&visit, bool insideMatrices) {
  auto newChildren = std::vector<ASTPtr>();
  if (insideMatrices || !checkType<ASTMatrix>()) {
    for (size_t i = 0; i < children.size(); i++) {
      ASTPtr res = children[i]->transformDfsPostOrder(
          std::forward<Transformer>(visit), insideMatrices);
      if (res != nullptr)
        newChildren.push_back(res);
    }
    this->children = newChildren;
  }
  ASTPtr res = visit(*this);
  return res;
}
