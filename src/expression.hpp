#pragma once
#include "rpn_node.hpp"
#include <cassert>
#include <vector>

const int UNKNOWN_DIM = -1;

class Expression {
public:
  OpType type;
  int rows;
  int cols;
  int dim; // 1, 2, or 3-dimensional space context
  FVMLocation location;
  std::vector<double> local_data;
  std::vector<Expression> children;

  Expression(OpType t, int r, int c, int d, FVMLocation loc,
             std::vector<double> data = {})
      : type(t), rows(r), cols(c), dim(d), location(loc),
        local_data(std::move(data)) {
    assert(dim == UNKNOWN_DIM || (dim >= 1 && dim <= 3));
  }

  void flatten(std::vector<RPNNode> &rpn_nodes,
               std::vector<double> &global_data) const {
    assert(dim != UNKNOWN_DIM);
    assert(location != FVMLocation::Unknown);
    for (const auto &child : children) {
      child.flatten(rpn_nodes, global_data);
    }

    RPNNode node;
    node.type = type;
    node.rows = rows;
    node.cols = cols;
    node.location = location;
    node.data_size = local_data.size();

    if (node.data_size > 0) {
      node.data_index = global_data.size();
      global_data.insert(global_data.end(), local_data.begin(),
                         local_data.end());
    } else {
      node.data_index = 0;
    }

    rpn_nodes.push_back(node);
  }

  std::pair<std::vector<double>, std::vector<RPNNode>> create() const {
    std::vector<double> global_data;
    std::vector<RPNNode> rpn_nodes;
    flatten(rpn_nodes, global_data);
    return {global_data, rpn_nodes};
  }
};

// Create an unknown field (defaults to 1D scalar field)
inline Expression createUnknown(int dim = 1, int rows = 1,
                                FVMLocation loc = FVMLocation::CellCenter) {
  return Expression(OpType::Variable, rows, 1, dim, loc);
}

// Create a constant scalar (Must explicitly declare its evaluation grid
// dimension)
inline Expression scalar(double val) {
  return Expression(OpType::Constant, 1, 1, UNKNOWN_DIM, FVMLocation::Unknown,
                    {val});
}

// Create a matrix constant
inline Expression mat(int rows, int cols, std::vector<double> values) {
  assert(rows > 0 && cols > 0);
  assert(values.size() == static_cast<size_t>(rows * cols));
  return Expression(OpType::Matrix, rows, cols, UNKNOWN_DIM,
                    FVMLocation::Unknown, values);
}

inline Expression matCols(std::vector<std::vector<double>> values) {
  assert(values.size() > 0);
  std::vector<double> res;
  for (size_t i = 0; i < values.size() - 1; i++) {
    assert(values[i].size() == values[i + 1].size());
    res.insert(res.end(), values[i].begin(), values[i].end());
  }
  return Expression(OpType::Matrix, values.size(), values[0].size(),
                    UNKNOWN_DIM, FVMLocation::Unknown, res);
}

inline Expression matRows(std::vector<std::vector<double>> values) {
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

inline Expression vec(int rows, std::initializer_list<double> values) {
  return mat(rows, 1, values);
}
inline Expression vec(std::vector<double> values) {
  return mat(values.size(), 1, values);
}

inline FVMLocation checkLocations(Expression &a, Expression &b) {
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

inline int checkDimensions(Expression &a, Expression &b) {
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

// --- Multi-Dimensional Verified Operator Overloads ---

inline Expression operator+(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Add, a.rows, a.cols, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

inline Expression operator-(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Sub, a.rows, a.cols, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

inline Expression operator*(Expression a, Expression b) {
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

// --- DIFFERENTIAL OPERATORS ---

inline Expression grad(Expression u) {
  assert(u.location == FVMLocation::CellCenter);

  int out_rows = u.rows;
  int out_cols = u.dim;

  Expression expr(OpType::Grad, out_rows, out_cols, u.dim,
                  FVMLocation::FaceCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

inline Expression div(Expression u) {
  assert(u.location == FVMLocation::FaceCenter);
  assert(u.cols == u.dim);

  // Divergence reduces face dimensions tracking payload back down to a scalar
  // 1x1 CellCenter space
  Expression expr(OpType::Div, u.rows, 1, u.dim, FVMLocation::CellCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

inline Expression dot(Expression a, Expression b) {
  auto dim = checkDimensions(a, b);
  auto loc = checkLocations(a, b);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Dot, 1, 1, dim, loc);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

inline Expression operator+(Expression a, double b) { return a + scalar(b); }

inline Expression operator-(Expression a, double b) { return a - scalar(b); }

inline Expression operator*(double val, Expression b) {
  return scalar(val) * b;
}
