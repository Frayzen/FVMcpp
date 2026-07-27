#pragma once
#include "rpn_node.hpp"
#include <cassert>
#include <vector>

class Expression {
private:
  Expression(OpType t, int r, int c, int d, FVMLocation loc,
             std::vector<double> data = {})
      : type(t), rows(r), cols(c), dim(d), location(loc),
        local_data(std::move(data)) {
    assert(dim >= 1 && dim <= 3);
  }

public:
  OpType type;
  int rows;
  int cols;
  int dim; // 1, 2, or 3-dimensional space context
  FVMLocation location;
  std::vector<double> local_data;
  std::vector<Expression> children;

  void setLocation(FVMLocation loc);

  void flatten(std::vector<RPNNode> &rpn_nodes,
               std::vector<double> &global_data);

  std::pair<std::vector<double>, std::vector<RPNNode>> create() {
    std::vector<double> global_data;
    std::vector<RPNNode> rpn_nodes;
    flatten(rpn_nodes, global_data);
    return {global_data, rpn_nodes};
  }

  Expression operator+(Expression b);

  Expression operator-(Expression b);

  Expression operator*(Expression b);

  Expression operator+(double b);

  Expression operator-(double b);

  Expression operator*(double val);

#define X(_, Fn) friend Expression Fn(Expression u);
  FunctionList
#undef X

      friend Expression div(Expression u);
  friend Expression grad(Expression u);
  friend Expression dot(Expression a, Expression b);
  friend class Symbols;
};

void printAST(std::ostream &os, const Expression &expr,
              const std::string &prefix = "", bool isLast = true);

inline std::ostream &operator<<(std::ostream &os, const Expression &expr) {
  printAST(os, expr, "", true);
  return os;
}

inline Expression operator*(double val, Expression &&o) { return o * val; }
inline Expression operator*(double val, Expression &o) { return o * val; }

Expression sin(Expression u);
Expression sinh(Expression u);
Expression cos(Expression u);
Expression cosh(Expression u);
Expression tan(Expression u);
Expression tanh(Expression u);

Expression grad(Expression u);
Expression div(Expression u);
Expression dot(Expression a, Expression b);

FVMLocation checkLocations(Expression &a, Expression &b);
int checkDimensions(const Expression &a, Expression &b);
