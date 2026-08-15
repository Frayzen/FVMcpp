#pragma once
#include "equation/ast/ast.hpp"
#include <variant>

class ASTUnknown;

class ASTAtomic : public AST {};
using ASTValuePtr = std::shared_ptr<ASTAtomic>;

class ASTScalar : public ASTAtomic {
public:
  const double scalar;
  ASTScalar(double scalar) : scalar(scalar) {}

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTScalar(" << scalar << ")";
  }

  ASTPtr copy() const override { return std::make_shared<ASTScalar>(scalar); }
};
struct ASTMatrixCoeff {
  std::variant<double, ASTValuePtr> v;

  ASTMatrixCoeff(double d) : v(d) {}
  ASTMatrixCoeff(int i)
      : v(static_cast<double>(i)) {} // disambiguate int explicitly
  ASTMatrixCoeff(ASTValuePtr p) : v(p) {}
};

class ASTMatrix : public AST {

public:
  size_t width;
  size_t height;
  ASTMatrix(size_t width, size_t height) : width(width), height(height) {};
  ASTMatrix(
      std::initializer_list<std::initializer_list<ASTMatrixCoeff>> initializer)
      : width(initializer.begin()->size()), height(initializer.size()) {
    assert(initializer.size() != 0);
    auto ref = initializer.begin()->size();
    for (auto &row : initializer) {
      assert(row.size() == ref);
      for (auto &coeff : row) {
        children.push_back(std::visit(
            [](auto &&v) -> ASTPtr {
              using T = std::decay_t<decltype(v)>;
              if constexpr (std::is_same_v<T, double>)
                return std::make_shared<ASTScalar>(v);
              else
                return v;
            },
            coeff.v));
      }
    }
  }

  ASTPtr operator()(size_t x, size_t y) { return children[y * width + x]; }

  std::ostream &print(std::ostream &os) const override {
    os << "ASTMatrix(height: " << height << " | width : " << width << ")";
    return os;
  }
  ASTPtr copy() const override {
    auto res = std::make_shared<ASTMatrix>(width, height);
    for (auto c : children)
      res->children.push_back(c->copy());
    return res;
  }
};

inline auto matrix(
    std::initializer_list<std::initializer_list<ASTMatrixCoeff>> initializer) {
  return std::make_shared<ASTMatrix>(initializer);
}

ASTPtr operator+(ASTPtr left, double right);
ASTPtr operator+(double left, ASTPtr right);
ASTPtr operator*(ASTPtr left, double right);
ASTPtr operator*(double left, ASTPtr right);
ASTPtr operator-(ASTPtr left, double right);
ASTPtr operator-(double left, ASTPtr right);
ASTPtr operator/(ASTPtr left, double right);
ASTPtr operator/(double left, ASTPtr right);
