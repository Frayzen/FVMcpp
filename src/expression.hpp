#pragma once
#include "rpn_node.hpp"
#include <cassert>
#include <vector>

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
    assert(dim >= 1 && dim <= 3);
  }

  void flatten(std::vector<RPNNode> &rpn_nodes,
               std::vector<double> &global_data) const {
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
inline Expression createUnknown(int dim = 1,
                                FVMLocation loc = FVMLocation::CellCenter) {
  return Expression(OpType::Variable, 1, 1, dim, loc);
}

// Create a constant scalar (Must explicitly declare its evaluation grid
// dimension)
inline Expression scalar(double val, int dim = 1) {
  return Expression(OpType::Constant, 1, 1, dim, FVMLocation::CellCenter,
                    {val});
}

// Create a matrix constant
inline Expression mat(int rows, int cols, int dim,
                      std::initializer_list<double> values) {
  assert(rows > 0 && cols > 0);
  assert(values.size() == static_cast<size_t>(rows * cols));
  return Expression(OpType::Matrix, rows, cols, dim, FVMLocation::CellCenter,
                    std::vector<double>(values));
}

// --- Multi-Dimensional Verified Operator Overloads ---

inline Expression operator+(Expression a, Expression b) {
  assert(a.dim == b.dim && "Dimension mismatch between Expressions!");
  assert(a.location == b.location);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Add, a.rows, a.cols, a.dim, a.location);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

inline Expression operator-(Expression a, Expression b) {
  assert(a.dim == b.dim && "Dimension mismatch between Expressions!");
  assert(a.location == b.location);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Sub, a.rows, a.cols, a.dim, a.location);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

inline Expression operator*(Expression a, Expression b) {
  assert(a.dim == b.dim && "Dimension mismatch between Expressions!");

  if (a.type == OpType::Constant) {
    Expression expr(OpType::Multiply, b.rows, b.cols, b.dim, b.location);
    expr.children.push_back(std::move(a));
    expr.children.push_back(std::move(b));
    return expr;
  }

  assert(a.location == b.location);
  assert(a.cols == b.rows);
  Expression expr(OpType::Multiply, a.rows, b.cols, a.dim, a.location);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}

// Allows 3.0 * expr shorthand by reading/inheriting context dimension directly
// from RHS node
inline Expression operator*(double val, Expression b) {
  return scalar(val, b.dim) * b;
}

// --- DIFFERENTIAL OPERATORS ---

inline Expression grad(Expression u) {
  assert(u.location == FVMLocation::CellCenter);
  assert(u.rows == 1);

  int out_rows = u.dim;
  int out_cols = u.cols;

  Expression expr(OpType::Grad, out_rows, out_cols, u.dim,
                  FVMLocation::FaceCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

inline Expression div(Expression u) {
  assert(u.location == FVMLocation::FaceCenter);
  assert(u.rows == u.dim);

  // Divergence reduces face dimensions tracking payload back down to a scalar
  // 1x1 CellCenter space
  Expression expr(OpType::Div, u.rows, 1, u.dim, FVMLocation::CellCenter);
  expr.children.push_back(std::move(u));
  return expr;
}

inline Expression dot(Expression a, Expression b) {
  assert(a.dim == b.dim && "Dimension mismatch between Expressions!");
  assert(a.location == b.location);
  assert(a.rows == b.rows && a.cols == b.cols);

  Expression expr(OpType::Dot, 1, 1, a.dim, a.location);
  expr.children.push_back(std::move(a));
  expr.children.push_back(std::move(b));
  return expr;
}
