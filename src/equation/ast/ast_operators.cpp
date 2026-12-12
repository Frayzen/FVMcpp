#include "ast_operators.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_values.hpp"
#include "equation/check.hpp"

static bool isZero(const ASTPtr &n) {
  auto s = n->checkType<ASTScalar>();
  return s && s->scalar == 0;
}

static bool isOne(const ASTPtr &n) {
  auto s = n->checkType<ASTScalar>();
  return s && s->scalar == 1;
}

template <typename NodeType>
std::vector<ASTPtr> operandsOf(const ASTPtr &node) {
  if (auto asOp = node->checkType<NodeType>()) {
    std::vector<ASTPtr> result;
    result.reserve(asOp->getChildren().size());
    for (auto &c : asOp->getChildren())
      result.push_back(c->copy());
    return result;
  }
  return {node->copy()};
}

template <typename NodeType>
ASTPtr foldConstants(std::vector<ASTPtr> operands, double identity,
                     double (*combine)(double, double)) {
  double acc = identity;
  bool sawScalar = false;
  std::vector<ASTPtr> rest;
  rest.reserve(operands.size());
  for (auto &op : operands) {
    if (auto s = op->checkType<ASTScalar>()) {
      acc = combine(acc, s->scalar);
      sawScalar = true;
    } else {
      rest.push_back(std::move(op));
    }
  }
  if (sawScalar && acc != identity)
    rest.push_back(std::make_shared<ASTScalar>(acc));

  if (rest.empty())
    return std::make_shared<ASTScalar>(acc);
  if (rest.size() == 1)
    return rest[0];
  return std::make_shared<NodeType>(std::move(rest));
}

// CHECK: an empty ASTPtr (e.g. default constructed) cannot be an operand
static void checkOperands(const ASTPtr &left, const ASTPtr &right) {
  checkEquation(left != nullptr && right != nullptr,
                "an operand is an empty expression");
}

ASTPtr operator+(ASTPtr left, ASTPtr right) {
  checkOperands(left, right);
  if (isZero(left))
    return right;
  if (isZero(right))
    return left;
  if (auto lScal = left->checkType<ASTScalar>())
    if (auto rScal = right->checkType<ASTScalar>())
      return std::make_shared<ASTScalar>(lScal->scalar + rScal->scalar);

  auto operands = operandsOf<ASTPlus>(left);
  auto rhsOperands = operandsOf<ASTPlus>(right);
  operands.insert(operands.end(), std::make_move_iterator(rhsOperands.begin()),
                  std::make_move_iterator(rhsOperands.end()));
  return foldConstants<ASTPlus>(std::move(operands), 0.0,
                                [](double a, double b) { return a + b; });
}

ASTPtr operator*(ASTPtr left, ASTPtr right) {
  checkOperands(left, right);
  if (isZero(left) || isZero(right))
    return std::make_shared<ASTScalar>(0);
  if (isOne(left))
    return right;
  if (isOne(right))
    return left;
  if (right->checkType<ASTScalar>() && left->checkType<ASTSum>())
    return right * left;
  if (auto lScal = left->checkType<ASTScalar>()) {
    if (auto rScal = right->checkType<ASTScalar>())
      return std::make_shared<ASTScalar>(lScal->scalar * rScal->scalar);
    else if (right->checkType<ASTSum>()) {
      // Work on a copy, the sum may be used elsewhere in the equation
      auto res = right->copy();
      res->getChildren()[0] = left * res->getChildren()[0];
      return res;
    }
  }

  auto operands = operandsOf<ASTMultiply>(left);
  auto rhsOperands = operandsOf<ASTMultiply>(right);
  operands.insert(operands.end(), std::make_move_iterator(rhsOperands.begin()),
                  std::make_move_iterator(rhsOperands.end()));
  return foldConstants<ASTMultiply>(std::move(operands), 1.0,
                                    [](double a, double b) { return a * b; });
}
ASTPtr operator-(ASTPtr left, ASTPtr right) {
  return left + (right * std::make_shared<ASTScalar>(-1));
}
