#include "expression.hpp"

static FVMLocation checkLocations(Expression &a, Expression &b) {
  if (a.location == FVMLocation::Unknown) {
    assert(b.location != FVMLocation::Unknown);
    a.location = b.location;
    return b.location;
  } else if (b.location == FVMLocation::Unknown) {
    assert(a.location != FVMLocation::Unknown);
    b.location = a.location;
    return a.location;
  }
  assert(a.location == b.location);
  return a.location;
}

static int checkDimensions(const Expression &a, Expression &b) {
  assert(a.dim == b.dim);
  assert(a.rows > 0 && a.cols > 0);
  assert(b.rows > 0 && b.cols > 0);
  return a.dim;
}

Expression Expression::operator+(Expression b) {
  auto dim = checkDimensions((*this), b);
  auto loc = checkLocations((*this), b);
  assert(rows == b.rows && cols == b.cols);

  Expression expr(OpType::Add, rows, cols, dim, loc);
  expr.children.push_back(std::move(*this));
  expr.children.push_back(std::move(b));
  return expr;
}

Expression Expression::operator-(Expression b) {
  auto dim = checkDimensions((*this), b);
  auto loc = checkLocations((*this), b);
  assert(rows == b.rows && cols == b.cols);

  Expression expr(OpType::Sub, rows, cols, dim, loc);
  expr.children.push_back(std::move(*this));
  expr.children.push_back(std::move(b));
  return expr;
}

Expression Expression::operator*(Expression b) {
  auto dim = checkDimensions((*this), b);
  auto loc = checkLocations((*this), b);

  if (type == OpType::Constant) {
    Expression expr(OpType::Multiply, b.rows, b.cols, dim, loc);
    expr.children.push_back(std::move(*this));
    expr.children.push_back(std::move(b));
    return expr;
  }

  assert(cols == b.rows);
  Expression expr(OpType::Multiply, rows, b.cols, dim, loc);
  expr.children.push_back(std::move(*this));
  expr.children.push_back(std::move(b));
  return expr;
}
Expression Expression::operator+(double b) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {b});
  return (*this) + scalar;
}

Expression Expression::operator-(double b) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {b});
  return (*this) - scalar;
}

Expression Expression::operator*(double b) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {b});
  return (*this) * scalar;
}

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
