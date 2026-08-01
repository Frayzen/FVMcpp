#include "assembler/assembler.hpp"
#include "matrix/equation_matrix_set.hpp"
#include "mesh/mesh.hpp"
#include "pde/symbols.hpp"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

struct StencilRes {
  double self = 0;
  double constant = 0;
  double left = 0;
  double right = 0;
};

void checkRes(std::initializer_list<StencilRes> stencil_initializer,
              EquationMatrixSet final_view) {
  std::vector stencils(stencil_initializer);
  REQUIRE(stencils.size() ==
          static_cast<size_t>(final_view.getCols() * final_view.getRows()));
  int cur = 0;
  REQUIRE(final_view.size() == 1);
  auto mat = final_view[0];
  for (size_t i = 0; i < final_view.getRows(); i++) {
    for (size_t j = 0; j < final_view.getCols(); j++) {
      auto eq = mat(i, j);
      auto stencil = stencils[cur++];
      REQUIRE(eq.constant() == Catch::Approx(stencil.constant));
      REQUIRE(eq.selfOr(0.0) == Catch::Approx(stencil.self));
      REQUIRE(eq.neighborOr(0, 0.0) == Catch::Approx(stencil.left));
      REQUIRE(eq.neighborOr(1, 0.0) == Catch::Approx(stencil.right));
    }
  }
}

#define CHECK_EQUATION_DIM1(pde, outputStencils)                               \
  SECTION(#pde) {                                                              \
    auto u = s.createUnknown();                                                \
    auto pde_system = pde;                                                     \
    auto [global_data, rpn_pipeline] = pde_system.create();                    \
    double data[1024];                                                         \
    FVMAssembler solver(rpn_pipeline, mesh);                                   \
    LocalAssembler context(mesh, 1, 1, data);                                  \
    auto final_view = solver.assembleLocalCell(context, global_data);          \
    checkRes(outputStencils, final_view);                                      \
  }

TEST_CASE("Basic systems", "[Basic Systems]") {
  Mesh mesh = createCartesianGrid({0}, {3}, {3});

  {
    Symbols s(mesh, 1);
    auto res = {
        StencilRes{.self = 1, .constant = 3},
    };
    CHECK_EQUATION_DIM1(u + 3.0, res)
  }
  {
    Symbols s(mesh, 2);
    auto m = s.matRows({{1.0, 0.0}, {0.0, -1.0}});
    auto res = {
        StencilRes{.self = -1, .constant = -1, .left = 1, .right = 1},
        StencilRes{.self = 3, .constant = -2, .left = -1, .right = -1},
    };
    CHECK_EQUATION_DIM1(u + div(grad(m * u)) - s.vec({1.0, 2.0}), res)
  }
  {
    Symbols s(mesh, 3);
    auto res = {
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
    };
    CHECK_EQUATION_DIM1(div(grad(u)), res)
  }
  {
    Symbols s(mesh, 2);
    auto res = {
        StencilRes{.self = -1, .constant = -5, .left = 1, .right = 1},
        StencilRes{.self = -1, .constant = -10, .left = 1, .right = 1},
    };
    CHECK_EQUATION_DIM1(u + div(grad(u)) - s.vec({5.0, 10.0}), res)
  }
  {
    Symbols s(mesh, 2);
    auto res = {
        StencilRes{.self = 5, .constant = -4},
        StencilRes{.self = 5, .constant = -4},
    };
    CHECK_EQUATION_DIM1(5.0 * u - s.vec({4.0, 4.0}), res)
  }
}
