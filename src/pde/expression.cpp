#include "expression.hpp"

FVMLocation checkLocations(Expression &a, Expression &b) {
  if (a.location == FVMLocation::Unknown &&
      b.location != FVMLocation::Unknown) {
    a.setLocation(b.location);
    return b.location;
  } else if (b.location == FVMLocation::Unknown &&
             a.location != FVMLocation::Unknown) {
    b.setLocation(a.location);
    return a.location;
  }
  assert(a.location == b.location);
  return a.location;
}

int checkDimensions(const Expression &a, Expression &b) {
  assert(a.dim == b.dim);
  assert(a.rows > 0 && a.cols > 0);
  assert(b.rows > 0 && b.cols > 0);
  return a.dim;
}

void Expression::setLocation(FVMLocation loc) {
  assert(location == FVMLocation::Unknown);
  location = loc;
  for (Expression &child : children)
    child.setLocation(loc);
}

void Expression::flatten(std::vector<RPNNode> &rpn_nodes,
                         std::vector<double> &global_data) {
  assert(location != FVMLocation::Unknown);
  for (auto &child : children) {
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
    global_data.insert(global_data.end(), local_data.begin(), local_data.end());
  } else {
    node.data_index = 0;
  }

  rpn_nodes.push_back(node);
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
Expression Expression::operator*(double val) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {val});
  return scalar * (*this);
}

Expression Expression::operator+(double b) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {b});
  return (*this) + scalar;
}

Expression Expression::operator-(double b) {
  Expression scalar(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {b});
  return (*this) - scalar;
}

void printAST(std::ostream &os, const Expression &expr,
              const std::string &prefix, bool isLast) {
  // Print current node
  os << prefix;
  os << (isLast ? "└── " : "├── ");

  // Node label
  os << expr.type;

  // Add value if it's a constant
  if (!expr.local_data.empty() && expr.local_data.size() == 1) {
    os << " [" << expr.local_data[0] << "]";
  } else if (!expr.local_data.empty()) {
    os << " [";
    for (size_t i = 0; i < std::min(expr.local_data.size(), size_t(3)); ++i) {
      if (i > 0)
        os << ", ";
      os << expr.local_data[i];
    }
    if (expr.local_data.size() > 3)
      os << ", ...";
    os << "]";
  }

  // Print dimensions
  os << " (" << expr.rows << "×" << expr.cols;
  os << " @" << expr.location << ")";

  // Print children
  if (!expr.children.empty()) {
    os << "\n";
    for (size_t i = 0; i < expr.children.size(); ++i) {
      bool isLastChild = (i == expr.children.size() - 1);
      std::string newPrefix = prefix + (isLast ? "    " : "│   ");
      printAST(os, expr.children[i], newPrefix, isLastChild);
    }
  } else {
    os << "\n";
  }
}
