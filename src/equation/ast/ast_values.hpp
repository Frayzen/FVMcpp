#pragma once
#include "equation/ast/ast.hpp"
#include "equation/ast/ast_operators.hpp"
#include "equation/check.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <cassert>
#include <cmath>
#include <variant>

class ASTUnknown;

class ASTAtomic : public AST {};

using ASTAtomicPtr = std::shared_ptr<ASTAtomic>;

class ASTScalar : public ASTAtomic {
public:
  const double scalar;
  ASTScalar(double scalar) : scalar(scalar) {
    // CHECK: a NaN or an infinity would silently spread to the whole solution
    checkEquation(std::isfinite(scalar), "a scalar is NaN or infinite");
  }

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTScalar(" << scalar << ")";
  }

  ASTPtr copy() const override { return std::make_shared<ASTScalar>(scalar); }

  RPN makeRPN() const override {
    return RPNNode(RPNTypeScalar, RPNData{.scalar = scalar});
  }
};

inline ASTPtr scalar(double scalar) {
  return std::make_shared<ASTScalar>(scalar);
}

struct ASTMatrixCoeff {
  std::variant<double, ASTAtomicPtr> v;

  ASTMatrixCoeff(double d) : v(d) {}
  ASTMatrixCoeff(int i)
      : v(static_cast<double>(i)) {} // disambiguate int explicitly
  ASTMatrixCoeff(ASTAtomicPtr p) : v(p) {}
};

class ASTMatrix : public AST {

public:
  size_t width;
  size_t height;
  ASTMatrix(size_t width, size_t height) : width(width), height(height) {};
  ASTMatrix(
      std::initializer_list<std::initializer_list<ASTMatrixCoeff>> initializer)
      : width(initializer.size() == 0 ? 0 : initializer.begin()->size()),
        height(initializer.size()) {
    // CHECK: a matrix needs at least one coefficient
    checkEquation(width != 0 && height != 0, "a matrix is empty");
    for (auto &row : initializer) {
      // CHECK: every row of a matrix has the same amount of coefficients
      checkEquation(row.size() == width,
                    "the rows of a matrix have different sizes");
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

  ASTPtr &operator()(size_t row, size_t col) {
    // Only reachable through an internal error, sizes are checked beforehand
    assert(row < height && col < width);
    return children[row * width + col];
  }

  std::string sizeToString() const {
    return std::to_string(height) + "x" + std::to_string(width);
  }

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

  ASTPtr leftMultiplyWithMat(ASTMatrix &left) override {
    // CHECK: (n x m) * (p x q) only exists when m == p
    checkEquation(left.width == height,
                  "cannot multiply a " + left.sizeToString() +
                      " matrix with a " + sizeToString() + " one");
    auto res = std::make_shared<ASTMatrix>(width, left.height);
    for (size_t j = 0; j < left.height; j++) {
      for (size_t i = 0; i < width; i++) {
        ASTPtr val = left(j, 0) * (*this)(0, i);
        for (size_t k = 1; k < left.width; k++) {
          val = val + left(j, k) * (*this)(k, i);
        }
        res->getChildren().push_back(val);
      }
    }
    return res;
  }

  ASTPtr additionMat(ASTMatrix &mat) override {
    // CHECK: only matrices of the same size can be added
    checkEquation(mat.width == width && mat.height == height,
                  "cannot add a " + mat.sizeToString() + " matrix to a " +
                      sizeToString() + " one");
    auto res = std::make_shared<ASTMatrix>(mat.width, mat.height);
    for (size_t j = 0; j < mat.height; j++) {
      for (size_t i = 0; i < width; i++) {
        res->getChildren().push_back(mat(j, i) + (*this)(j, i));
      }
    }
    return res;
  };

  RPN makeRPN() const override {
    assert(false && "Cannot make ASTMatrix RPN");
    return RPN{};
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
ASTPtr operator/(ASTPtr left, ASTPtr right);
ASTPtr operator/(double left, ASTPtr right);
