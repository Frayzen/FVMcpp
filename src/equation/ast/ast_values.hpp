#pragma once
#include "equation/ast/ast.hpp"
#include <variant>

class ASTUnknown;

class ASTValue : public AST {
public:
  const ssize_t width;
  const ssize_t height;
  ASTValue(size_t width, size_t height) : width(width), height(height) {}
};

class ASTScalar : public ASTValue {
public:
  const double scalar;
  ASTScalar(double scalar) : ASTValue(-1, -1), scalar(scalar) {}

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTScalar(" << scalar << ")";
  }
};
struct ASTMatrixCoeff {
  std::variant<double, ASTPtr> v;

  ASTMatrixCoeff(double d) : v(d) {}
  ASTMatrixCoeff(int i)
      : v(static_cast<double>(i)) {} // disambiguate int explicitly
  template <typename T, typename = std::enable_if_t<std::is_base_of_v<AST, T>>>
  ASTMatrixCoeff(std::shared_ptr<T> p) : v(ASTPtr(std::move(p))) {}
};

class ASTMatrix : public ASTValue {

  std::vector<ASTPtr> data;

public:
  ASTMatrix(
      std::initializer_list<std::initializer_list<ASTMatrixCoeff>> initializer)
      : ASTValue(initializer.begin()->size(), initializer.size()),
        data(width * height) {
    assert(initializer.size() != 0);
    auto ref = initializer.begin()->size();
    size_t i = 0;
    for (auto &row : initializer) {
      assert(row.size() == ref);
      for (auto &coeff : row) {
        data[i++] = std::visit(
            [](auto &&v) -> ASTPtr {
              using T = std::decay_t<decltype(v)>;
              if constexpr (std::is_same_v<T, double>)
                return std::make_shared<ASTScalar>(v);
              else
                return v;
            },
            coeff.v);
      }
    }
  }

  std::ostream &print(std::ostream &os) const override {
    os << "ASTMatrix(width: " << width << " | height : " << height << ")";
    // os << "\n";
    // for (ssize_t i = 0; i < width * height; i++)
    //   os << *data[i] << "\n";
    return os;
  }
};

inline auto matrix(
    std::initializer_list<std::initializer_list<ASTMatrixCoeff>> initializer) {
  return std::make_shared<ASTMatrix>(initializer);
}

auto operator+(ASTPtr left, double right);
auto operator+(double left, ASTPtr right);
auto operator*(ASTPtr left, double right);
auto operator*(double left, ASTPtr right);
auto operator-(ASTPtr left, double right);
auto operator-(double left, ASTPtr right);
auto operator/(ASTPtr left, double right);
auto operator/(double left, ASTPtr right);
