#include "symbols.hpp"
#include "mesh/geometry.hpp"
#include "mesh/mesh.hpp"

Symbols::Symbols(Mesh &m) : Symbols(m.getGeometry().dimension) {};
Symbols::Symbols(Mesh &m, size_t unknownSize)
    : Symbols(m.getGeometry().dimension, unknownSize) {};

Expression Symbols::createSpaceVector() const {
  return Expression(OpType::SpaceVector, 1, 1, dim, FVMLocation::Unknown);
};
Expression Symbols::createXVar() const {
  return Expression(OpType::SpaceVarX, 1, 1, dim, FVMLocation::Unknown);
};
Expression Symbols::createYVar() const {
  assert(dim > Dimension::one);
  return Expression(OpType::SpaceVarY, 1, 1, dim, FVMLocation::Unknown);
};
Expression Symbols::createZVar() const {
  assert(dim > Dimension::two);
  return Expression(OpType::SpaceVarZ, 1, 1, dim, FVMLocation::Unknown);
};

Expression Symbols::createUnknown(FVMLocation loc) const {
  return Expression(OpType::Unknown, unknownSize, 1, dim, loc);
}

Expression Symbols::scalar(double val) const {
  return Expression(OpType::Constant, 1, 1, dim, FVMLocation::Unknown, {val});
}

Expression Symbols::mat(int rows, int cols, std::vector<double> values) const {
  assert(rows > 0 && cols > 0);
  assert(values.size() == static_cast<size_t>(rows * cols));
  return Expression(OpType::Matrix, rows, cols, dim, FVMLocation::Unknown,
                    values);
}

Expression Symbols::matCols(std::vector<std::vector<double>> values) const {
  assert(values.size() > 0);
  std::vector<double> res;
  for (size_t i = 0; i < values.size() - 1; i++) {
    assert(values[i].size() == values[i + 1].size());
    res.insert(res.end(), values[i].begin(), values[i].end());
  }
  return Expression(OpType::Matrix, values.size(), values[0].size(), dim,
                    FVMLocation::Unknown, res);
}

Expression Symbols::matRows(std::vector<std::vector<double>> values) const {
  assert(values.size() > 0);
  std::vector<double> res;
  for (size_t i = 0; i < values.size(); i++) {
    if (i < values.size() - 1) {
      assert(values[i].size() == values[i + 1].size());
    }
    res.insert(res.end(), values[i].begin(), values[i].end());
  }
  return Expression(OpType::Matrix, values.size(), values[0].size(), dim,
                    FVMLocation::Unknown, res);
}

Expression Symbols::vec(std::initializer_list<double> values) const {
  return mat(values.size(), 1, values);
}
