#include "ast.hpp"
#include "equation/ast/ast_values.hpp"

ASTPtr applyToEveryCoefficient(ASTMatrix &mat, ASTPtr rhs, OpType opType) {
  auto res = std::make_shared<ASTMatrix>(mat.width, mat.height);
  for (size_t i = 0; i < res->height; i++) {
    for (size_t j = 0; j < res->width; j++) {
      if (opType == OpTypeMul)
        res->getChildren().push_back(mat(i, j) * rhs->shared_from_this());
      else if (opType == OpTypeAdd)
        res->getChildren().push_back(mat(i, j) + rhs->shared_from_this());
    }
  }
  return res;
}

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

void AST::dfsPreOrder(Visitor &&visitor) {
  if (!visitor(*this))
    return;
  for (auto &child : children)
    child->dfsPreOrder(std::forward<Visitor>(visitor));
}
