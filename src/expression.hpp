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

Expression createUnknown(int dim = 1, int rows = 1,
                         FVMLocation loc = FVMLocation::CellCenter);

Expression scalar(double val);

Expression mat(int rows, int cols, std::vector<double> values);

Expression matCols(std::vector<std::vector<double>> values);

Expression matRows(std::vector<std::vector<double>> values);

Expression vec(int rows, std::initializer_list<double> values);

Expression vec(std::vector<double> values);

FVMLocation checkLocations(Expression &a, Expression &b);

int checkDimensions(Expression &a, Expression &b);

Expression operator+(Expression a, Expression b);

Expression operator-(Expression a, Expression b);

Expression operator*(Expression a, Expression b);

Expression grad(Expression u);

Expression div(Expression u);

Expression dot(Expression a, Expression b);

Expression operator+(Expression a, double b);

Expression operator-(Expression a, double b);

Expression operator*(double val, Expression b);
