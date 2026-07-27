#include "pde/expression.hpp"

#define X(Name, Fn)                                                            \
  Expression Fn(Expression u) {                                                \
    Expression expr(OpType::Name, u.rows, u.cols, u.dim, u.location);          \
    expr.children.push_back(std::move(u));                                     \
    return expr;                                                               \
  }
FunctionList
#undef X

    Expression grad(Expression u) {
  assert(u.location == FVMLocation::CellCenter);

  int out_rows = u.rows;
  int out_cols = u.dim;

  Expression expr(OpType::Grad, out_rows, out_cols, u.dim,
                  FVMLocation::FaceCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

Expression div(Expression u) {
  assert(u.location == FVMLocation::FaceCenter);
  assert(u.cols == u.dim);

  Expression expr(OpType::Div, u.rows, 1, u.dim, FVMLocation::CellCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

Expression dot(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Dot, 1, 1, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}
