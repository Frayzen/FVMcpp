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

  void flatten(std::vector<RPNNode> &rpn_nodes,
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
      global_data.insert(global_data.end(), local_data.begin(),
                         local_data.end());
    } else {
      node.data_index = 0;
    }

    rpn_nodes.push_back(node);
  }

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

  friend Expression operator*(double val, Expression &o);
  friend Expression div(Expression u);
  friend Expression grad(Expression u);
  friend Expression dot(Expression a, Expression b);
  friend class Symbols;
};

inline Expression operator*(double val, Expression &o) { return o * val; }

Expression grad(Expression u);
Expression div(Expression u);
Expression dot(Expression a, Expression b);
