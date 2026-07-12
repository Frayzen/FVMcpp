#include "expression.hpp"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <solver.hpp>

Mesh create1DMesh() {
  Mesh mesh(1);

  mesh.nodes = {{0.0}, {1.0}, {2.0}, {3.0}};

  // 3 Cells -> Nodes mapping via clean API
  mesh.cell_to_nodes.appendRow({0, 1}); // Cell 0
  mesh.cell_to_nodes.appendRow({1, 2}); // Cell 1
  mesh.cell_to_nodes.appendRow({2, 3}); // Cell 2

  // 4 Faces (Each 1D face points directly to 1 node index)
  mesh.face_node_indices = {0, 1, 2, 3};

  // 3 Cells -> Faces mapping via clean API
  mesh.cell_to_faces.appendRow({0, 1}); // Cell 0 bounded by face 0, 1
  mesh.cell_to_faces.appendRow({1, 2}); // Cell 1 bounded by face 1, 2
  mesh.cell_to_faces.appendRow({2, 3}); // Cell 2 bounded by face 2, 3

  return mesh;
}

static Mesh mesh = create1DMesh();

struct StencilRes {
  double self = 0;
  double constant = 0;
  double left = 0;
  double right = 0;
};

void checkRes(std::initializer_list<StencilRes> stencil_initializer,
              MatrixView final_view) {
  std::vector stencils(stencil_initializer);
  REQUIRE(stencils.size() == final_view.getCols() * final_view.getRows());
  int cur = 0;
  for (int i = 0; i < final_view.getRows(); i++) {
    for (int j = 0; j < final_view.getCols(); j++) {
      auto eq_list = final_view.cellEquations(i, j);
      REQUIRE(eq_list.getTotalEquations() == 1);
      auto eq = eq_list.getEquation(0);
      auto stencil = stencils[cur++];
      REQUIRE(eq.constant() == Catch::Approx(stencil.constant));
      REQUIRE(eq.self() == Catch::Approx(stencil.self));
      REQUIRE(eq.neighbor(0) == Catch::Approx(stencil.left));
      REQUIRE(eq.neighbor(1) == Catch::Approx(stencil.right));
    }
  }
}

#define CHECK_EQUATION_DIM1(vecSize, pde, outputStencils)                      \
  SECTION(#pde) {                                                              \
    auto u = createUnknown(1, vecSize, FVMLocation::CellCenter);               \
    auto pde_system = pde;                                                     \
    auto [global_data, rpn_pipeline] = pde_system.create();                    \
    double data[1024];                                                         \
    FVMSolver solver(rpn_pipeline, mesh);                                      \
    SolverContext context(2, 1, data);                                         \
    MatrixView final_view = solver.solveLocalCell(context, global_data);       \
    checkRes(outputStencils, final_view);                                      \
  }

TEST_CASE("Basic systems", "[Basic Systems]") {
  {
    auto res = {
        StencilRes{.self = 1, .constant = 3},
    };
    CHECK_EQUATION_DIM1(1, u + 3.0, res)
  }
  {
    auto m = matRows({{1.0, 0.0}, {0.0, -1.0}});
    auto res = {
        StencilRes{.self = -1, .constant = -1, .left = 1, .right = 1},
        StencilRes{.self = 3, .constant = -2, .left = -1, .right = -1},
    };
    CHECK_EQUATION_DIM1(2, u + div(grad(m * u)) - vec({1.0, 2.0}), res)
  }
  {
    auto res = {
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
        StencilRes{.self = -2, .constant = 0, .left = 1, .right = 1},
    };
    CHECK_EQUATION_DIM1(3, div(grad(u)), res)
  }
  {
    auto res = {
        StencilRes{.self = -1, .constant = -5, .left = 1, .right = 1},
        StencilRes{.self = -1, .constant = -10, .left = 1, .right = 1},
    };
    CHECK_EQUATION_DIM1(2, u + div(grad(u)) - vec({5.0, 10.0}), res)
  }
  {
    auto res = {
        StencilRes{.self = 5, .constant = -4},
        StencilRes{.self = 5, .constant = -4},
    };
    CHECK_EQUATION_DIM1(2, 5.0 * u - vec({4.0, 4.0}), res)
  }
}
