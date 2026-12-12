#include "validate.hpp"
#include "equation/ast/ast_field.hpp"
#include "equation/ast/ast_mesh.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"
#include "equation/check.hpp"
#include <algorithm>
#include <string>
#include <vector>

// An index that can be used, and the one it was summed from (itself for the
// root index)
struct ScopedIndex {
  IndexSlot index;
  IndexSlot source;
};
using Scope = std::vector<ScopedIndex>;

// CHECK: the index given by a sum only exists inside of this sum. Using it
// outside (or using the one of another system) would read an unrelated item.
static ScopedIndex checkInScope(const IndexRef &index, const Scope &scope) {
  auto it =
      std::find_if(scope.begin(), scope.end(), [&](const ScopedIndex &scoped) {
        return scoped.index == index.value;
      });
  checkEquation(it != scope.end(),
                "an index of type " + toString(index.location) +
                    " is used outside of the sum or system that created it");
  return *it;
}

// CHECK: the face or node must come from a sum over this very cell, otherwise
// it may not be attached to it: their normal or distance would not exist
static void checkAttached(const IndexRef &cell, const IndexRef &other,
                          const Scope &scope) {
  checkInScope(cell, scope);
  checkEquation(
      checkInScope(other, scope).source == cell.value,
      "a " + toString(other.location) +
          " is used with a cell but does not come from a sum over it");
}

static bool containsSum(const ASTPtr &ast) {
  if (ast->checkType<ASTSum>())
    return true;
  const auto &children = ast->getChildren();
  return std::any_of(children.begin(), children.end(), containsSum);
}

// Returns whether the node depends on an unknown
static bool validateNode(const ASTPtr &node, Scope &scope) {
  // CHECK: an empty ASTPtr (e.g. default constructed) is not an expression
  checkEquation(node != nullptr, "it contains an empty expression");

  if (auto unknown = node->checkType<ASTUnknown>()) {
    checkInScope(unknown->index, scope);
    return true;
  }
  if (auto volume = node->checkType<ASTVolume>())
    checkInScope(volume->index, scope);
  if (auto normal = node->checkType<ASTNormal>())
    checkAttached(normal->cell, normal->other, scope);
  if (auto distance = node->checkType<ASTDistance>())
    checkAttached(distance->cell, distance->face, scope);
  if (auto field = node->checkType<ASTField>())
    checkInScope(field->index, scope);
  if (auto position = node->checkType<ASTPosition>())
    checkInScope(position->index, scope);

  // CHECK: a matrix holds exactly one expression per coefficient
  if (auto mat = node->checkType<ASTMatrix>())
    checkEquation(mat->getChildren().size() == mat->width * mat->height,
                  "a matrix does not have width * height coefficients");

  auto sum = node->checkType<ASTSum>();
  if (sum) {
    checkInScope(sum->set->sourceIndex, scope);
    if (sum->set->faceIndex)
      checkAttached(sum->set->sourceIndex, *sum->set->faceIndex, scope);
    scope.push_back(
        {sum->set->createdIndex.value, sum->set->sourceIndex.value});
  }
  size_t childrenWithUnknown = 0;
  for (const ASTPtr &child : node->getChildren())
    childrenWithUnknown += validateNode(child, scope);
  if (sum)
    scope.pop_back();

  // CHECK: u * u cannot be expressed in a linear system
  if (node->checkType<ASTMultiply>())
    checkEquation(childrenWithUnknown <= 1,
                  "non linear term, two unknowns are multiplied together");

  if (node->checkType<ASTFunction>() && !sum) {
    // CHECK: neither can sin(u), cos(u) or 1 / u
    checkEquation(childrenWithUnknown == 0,
                  "non linear term, sin, cos or inverse of an unknown");
    // CHECK: the items of a sum are directly added to the system one by one, so
    // the total is never available to compute its sin, cos or inverse
    checkEquation(!containsSum(node->getChildren()[0]),
                  "sin, cos or inverse of a sum is not supported");
  }

  return childrenWithUnknown > 0;
}

void validateEquation(const ASTPtr &ast, const IndexRef &rootIndex) {
  Scope scope{{rootIndex.value, rootIndex.value}};
  validateNode(ast, scope);
}

bool containsUnknown(const ASTPtr &ast) {
  if (ast->checkType<ASTUnknown>())
    return true;
  const auto &children = ast->getChildren();
  return std::any_of(children.begin(), children.end(), containsUnknown);
}
