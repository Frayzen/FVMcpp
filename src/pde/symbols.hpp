#include "mesh/dimension.hpp"
#include "mesh/mesh.hpp"
#include "pde/expression.hpp"
class Symbols {
  const Dimension dim;
  const size_t unknownSize;

public:
  Symbols(Dimension dim, size_t unknownSize)
      : dim(dim), unknownSize(unknownSize) {};

  Symbols(Dimension dim) : Symbols(dim, (size_t)dim) {};
  Symbols(Mesh &m) : Symbols(m.geometry.dimension) {};
  Symbols(Mesh &m, size_t unknownSize)
      : Symbols(m.geometry.dimension, unknownSize) {};

  Expression createUnknown(FVMLocation loc = FVMLocation::CellCenter) const;
  Expression createSpaceVector() const;
  Expression createXVar() const;
  Expression createYVar() const;
  Expression createZVar() const;

  Expression scalar(double val) const;

  Expression mat(int rows, int cols, std::vector<double> values) const;

  Expression matCols(std::vector<std::vector<double>> values) const;

  Expression matRows(std::vector<std::vector<double>> values) const;

  Expression vec(std::initializer_list<double> values) const;
};
