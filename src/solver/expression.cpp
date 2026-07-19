#include "expression.hpp"

Expression createUnknown(int dim, int rows, FVMLocation loc) {
  return Expression(OpType::Variable, rows, 1, dim, loc);
}

Expression scalar(double val) {
  return Expression(OpType::Constant, 1, 1, UNKNOWN_DIM, FVMLocation::Unknown,
                    {val});
}

Expression mat(int rows, int cols, std::vector<double> values) {
  assert(rows > 0 && cols > 0);
  assert(values.size() == static_cast<size_t>(rows * cols));
  return Expression(OpType::Matrix, rows, cols, UNKNOWN_DIM,
                    FVMLocation::Unknown, values);
}

Expression matCols(std::vector<std::vector<double>> values) {
  assert(values.size() > 0);
  std::vector<double> res;
  for (size_t i = 0; i < values.size() - 1; i++) {
    assert(values[i].size() == values[i + 1].size());
    res.insert(res.end(), values[i].begin(), values[i].end());
  }
  return Expression(OpType::Matrix, values.size(), values[0].size(),
                    UNKNOWN_DIM, FVMLocation::Unknown, res);
}

Expression matRows(std::vector<std::vector<double>> values) {
  assert(values.size() > 0);
  std::vector<double> res;
  for (size_t i = 0; i < values.size(); i++) {
    if (i < values.size() - 1) {
      assert(values[i].size() == values[i + 1].size());
    }
    res.insert(res.end(), values[i].begin(), values[i].end());
  }
  return Expression(OpType::Matrix, values.size(), values[0].size(),
                    UNKNOWN_DIM, FVMLocation::Unknown, res);
}

Expression vec(int rows, std::initializer_list<double> values) {
  return mat(rows, 1, values);
}
Expression vec(std::vector<double> values) {
  return mat(values.size(), 1, values);
}

FVMLocation checkLocations(Expression &a, Expression &b) {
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

int checkDimensions(Expression &a, Expression &b) {
  if (a.dim == UNKNOWN_DIM) {
    a.dim = b.dim;
    return b.dim;
  } else if (b.dim == UNKNOWN_DIM) {
    b.dim = a.dim;
    return a.dim;
  }
  assert(a.dim == b.dim);
  assert(a.rows > 0 && a.cols > 0);
  assert(b.rows > 0 && b.cols > 0);
  return a.dim;
}

Expression operator+(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Add, a.rows, a.cols, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

Expression operator-(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Sub, a.rows, a.cols, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

Expression operator*(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);

  if (a.type == OpType::Constant) {
    Expression expr(OpType::Multiply, b.rows, b.cols, dim, loc);
    expr.children.push_back(std::move(a));
    expr.children.push_back(std::move(b));
    return expr;
  }

  assert(a.cols == b.rows);
  Expression expr(OpType::Multiply, a.rows, b.cols, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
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

Expression operator+(Expression a, double b) { return a + scalar(b); }

Expression operator-(Expression a, double b) { return a - scalar(b); }

Expression operator*(double val, Expression b) { return scalar(val) * b; }
