#include "solver/bicgstab.hpp"
#include "utils.hpp"
#include <cmath>
#include <functional>
#include <numbers>

/*
 * The error must be divided by 4 each time the cells are twice as small. A
 * mistake in a coefficient usually gives a solution that looks right, but not
 * at this speed.
 */

constexpr double pi = std::numbers::pi;

using Equation =
    std::function<ASTPtr(Mesh &, const CellUnknown &, const CellRef &)>;
using Exact = std::function<double(double, double)>;

// Average error of the solution, over every row
static double
solutionError(size_t size, const std::vector<Exact> &exact,
              const std::function<Equation(Mesh &)> &makeEquation) {
  // The cells are not squares
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {size, size * 3 / 2});
  const Equation equation = makeEquation(mesh);
  const auto res = solveBiCGStab(
      assemble(mesh, exact.size(), [&](const CellUnknown &u, const CellRef &j) {
        return equation(mesh, u, j);
      }));
  const auto centers = mesh.cellBarycenters();
  double sum = 0;
  for (CellId cell : mesh.topology.cells())
    for (size_t row = 0; row < exact.size(); row++) {
      const double error = res.solution(size_t(cell) * exact.size() + row) -
                           exact[row](centers(cell, 0), centers(cell, 1));
      sum += error * error;
    }
  return std::sqrt(sum / res.solution.size());
}

static void
checkSecondOrder(const std::vector<Exact> &exact,
                 const std::function<Equation(Mesh &)> &makeEquation) {
  double previous = solutionError(10, exact, makeEquation);
  for (size_t size : {20, 40, 80}) {
    const double error = solutionError(size, exact, makeEquation);
    INFO("size " << size << ": " << error << " after " << previous);
    CHECK(std::log2(previous / error) > 1.85);
    previous = error;
  }
}

TEST_CASE("Poisson converges at the expected speed", "[convergence]") {
  checkSecondOrder(
      {[](double x, double y) { return std::sin(pi * x) * std::cos(pi * y); }},
      [](Mesh &mesh) -> Equation {
        auto boundary = makeField(mesh, [](const BoundFaceRef &b) {
          return sin(pi * position(b, 0)) * cos(pi * position(b, 1));
        });
        return [=](Mesh &, const CellUnknown &u, const CellRef &j) {
          return laplacian(u, j, boundary) + 2 * pi * pi *
                                                 sin(pi * position(j, 0)) *
                                                 cos(pi * position(j, 1));
        };
      });
}

TEST_CASE("Neumann conditions converge at the expected speed",
          "[convergence]") {
  // The derivatives of cos(pi x) cos(pi y) are 0 on the whole boundary, the one
  // of x^2 is 2 on the right
  checkSecondOrder(
      {[](double x, double y) {
        return std::cos(pi * x) * std::cos(pi * y) + x * x;
      }},
      [](Mesh &mesh) -> Equation {
        Neumann boundary{makeField(mesh, [](const BoundFaceRef &b) {
          // 1 on the right side, 0 on the others where x < 1: the faces of the
          // top and of the bottom have their center inside
          return scalar(0) * position(b, 0);
        })};
        for (BoundFaceId b = 0; b < mesh.topology.numBoundaryFaces(); b++) {
          const FaceId face = mesh.topology.getBoundFaceToFace()[b];
          if (mesh.faceBarycenters()(face, 0) > 1 - 1e-9)
            boundary.derivative(b, 0) = 2;
        }
        // u - laplacian(u) = source
        return [=](Mesh &, const CellUnknown &u, const CellRef &j) {
          return u(j) - laplacian(u, j, boundary) -
                 (1 + 2 * pi * pi) * cos(pi * position(j, 0)) *
                     cos(pi * position(j, 1)) -
                 position(j, 0) * position(j, 0) + 2;
        };
      });
}

TEST_CASE("Transport and diffusion converge at the expected speed",
          "[convergence]") {
  // laplacian(u) - 3 du/dx + 2 du/dy + source = 0, not symmetric
  checkSecondOrder(
      {[](double x, double y) { return std::sin(pi * x) * std::cos(pi * y); }},
      [](Mesh &mesh) -> Equation {
        auto boundary = makeField(mesh, [](const BoundFaceRef &b) {
          return sin(pi * position(b, 0)) * cos(pi * position(b, 1));
        });
        return [=](Mesh &, const CellUnknown &u, const CellRef &j) {
          auto x = pi * position(j, 0), y = pi * position(j, 1);
          return div(j,
                     [&](const FaceRef &f) {
                       ASTPtr onFace = acrossFace(j, f,
                                                  [&](const CellRef &k) {
                                                    return (u(j) + u(k)) / 2;
                                                  }) +
                                       onBoundary(f, boundary);
                       return grad(u, j, f, boundary) -
                              onFace * matrix({{3, -2}});
                     }) +
                 2 * pi * pi * sin(x) * cos(y) + 3 * pi * cos(x) * cos(y) +
                 2 * pi * sin(x) * sin(y);
        };
      });
}

TEST_CASE("Two linked unknowns converge at the expected speed",
          "[convergence]") {
  // laplacian(u) + v + ... = 0 and laplacian(v) - u + ... = 0, with
  // u = sin(pi x) sin(pi y) and v = x (1 - x) y
  checkSecondOrder(
      {[](double x, double y) { return std::sin(pi * x) * std::sin(pi * y); },
       [](double x, double y) { return x * (1 - x) * y; }},
      [](Mesh &mesh) -> Equation {
        auto boundary = makeField(mesh, [](const BoundFaceRef &b) {
          auto x = position(b, 0), y = position(b, 1);
          return sin(pi * x) * sin(pi * y) * matrix({{1}, {0}}) +
                 x * (1 - x) * y * matrix({{0}, {1}});
        });
        return [=](Mesh &, const CellUnknown &u, const CellRef &j) {
          auto x = position(j, 0), y = position(j, 1);
          auto exactU = [&] { return sin(pi * x) * sin(pi * y); };
          auto exactV = [&] { return x * (1 - x) * y; };
          return laplacian(u, j, boundary) + matrix({{0, 1}, {-1, 0}}) * u(j) +
                 (2 * pi * pi * exactU() - exactV()) * matrix({{1}, {0}}) +
                 (2 * y + exactU()) * matrix({{0}, {1}});
        };
      });
}
