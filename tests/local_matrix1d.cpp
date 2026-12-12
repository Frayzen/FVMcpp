#include "utils.hpp"

struct StencilRes {
  double self = 0;
  double constant = 0;
  double left = 0;
  double right = 0;
};

// Check the rows of the interior cell of a 1D mesh of 3 cells, with one stencil
// per row of the unknown. The rows of the unknown must not be coupled.
static void checkRes(const std::vector<StencilRes> &stencils,
                     const LinearSystemMatrix &sys) {
  const size_t size = stencils.size();
  REQUIRE(sys.knowns.size() == 3 * size);
  auto dense = toDense(sys, 3 * size);
  for (size_t i = 0; i < size; i++) {
    const size_t row = size + i;
    const auto &stencil = stencils[i];
    INFO("row " << i << " of the unknown");
    // The constant is moved to the right hand side
    REQUIRE(sys.knowns(row) == Catch::Approx(-stencil.constant));
    for (size_t col = 0; col < 3 * size; col++) {
      double expected = 0;
      if (col == i)
        expected = stencil.left;
      else if (col == row)
        expected = stencil.self;
      else if (col == 2 * size + i)
        expected = stencil.right;
      INFO("column " << col);
      REQUIRE(dense(row, col) == Catch::Approx(expected));
    }
  }
}

#define CHECK_EQUATION_DIM1(pde, ...)                                          \
  SECTION(#pde) {                                                              \
    std::vector<StencilRes> stencils = {__VA_ARGS__};                          \
    checkRes(stencils,                                                         \
             assemble(mesh, stencils.size(),                                   \
                      [&](const CellUnknown &u, const CellRef &j) -> ASTPtr {  \
                        return pde;                                            \
                      }));                                                     \
  }

static ASTPtr vec(double a, double b) { return matrix({{a}, {b}}); }

static ASTPtr diffusionWithMatrix(const CellUnknown &u, const CellRef &j,
                                  const BoundFaceField &boundary) {
  auto m = matrix({{1.0, 0.0}, {0.0, -1.0}});
  return div(j, [&](const FaceRef &f) { return m * grad(u, j, f, boundary); });
}

TEST_CASE("Basic systems", "[Basic Systems]") {
  Mesh mesh = createCartesianGrid({0}, {3}, {3});
  auto zero = zeroBoundary(mesh);

  CHECK_EQUATION_DIM1(u(j) + 3.0, {.self = 1, .constant = 3})
  CHECK_EQUATION_DIM1(u(j) + diffusionWithMatrix(u, j, zero) - vec(1.0, 2.0),
                      {.self = -1, .constant = -1, .left = 1, .right = 1},
                      {.self = 3, .constant = -2, .left = -1, .right = -1})
  CHECK_EQUATION_DIM1(laplacian(u, j, zero),
                      {.self = -2, .constant = 0, .left = 1, .right = 1},
                      {.self = -2, .constant = 0, .left = 1, .right = 1},
                      {.self = -2, .constant = 0, .left = 1, .right = 1})
  CHECK_EQUATION_DIM1(u(j) + laplacian(u, j, zero) - vec(5.0, 10.0),
                      {.self = -1, .constant = -5, .left = 1, .right = 1},
                      {.self = -1, .constant = -10, .left = 1, .right = 1})
  CHECK_EQUATION_DIM1(5.0 * u(j) - vec(4.0, 4.0), {.self = 5, .constant = -4},
                      {.self = 5, .constant = -4})
}
