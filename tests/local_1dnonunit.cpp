#include "assembler/assembler.hpp"
#include "mesh/mesh.hpp"
#include "pde/symbols.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

TEST_CASE("Non-unit mesh values", "[non-unit-mesh][values]") {
  SECTION("Laplacian scales with dx") {
    // Domain length = 6, 3 cells => dx = 2
    Mesh mesh = createCartesianGrid({0}, {6}, {3});

    Symbols s(mesh);
    auto u = s.createUnknown();
    auto [global_data, pipeline] = div(grad(u)).create();

    double data[1024] = {};
    FVMAssembler solver(pipeline, mesh);
    LocalAssembler context(mesh, 1, data, FVMLocation::CellCenter);

    // Interior cell
    EquationMatrixSet view = solver.assembleLocalCell(context, global_data);

    REQUIRE(view.size() == 1);
    auto eq = view[0](0, 0);

    // dx = 2 -> 1/dx² = 1/4
    REQUIRE(eq.self() == Catch::Approx(-0.5));
    REQUIRE(eq.neighbor(0) == Catch::Approx(0.25));
    REQUIRE(eq.neighbor(1) == Catch::Approx(0.25));
    REQUIRE(eq.constant() == Catch::Approx(0.0));
  }

  SECTION("Identity operator unaffected by mesh spacing") {
    Mesh mesh = createCartesianGrid({0}, {10}, {5});

    Symbols s(mesh);
    auto u = s.createUnknown();
    auto [global_data, pipeline] = (u + 3.0).create();

    double data[1024] = {};
    FVMAssembler solver(pipeline, mesh);
    LocalAssembler context(mesh, 1, data, FVMLocation::CellCenter);

    EquationMatrixSet view = solver.assembleLocalCell(context, global_data);

    REQUIRE(view.size() == 1);
    REQUIRE(view.amountCoeffs() == 2);
    auto eq = view[0](0, 0);

    REQUIRE(eq.self() == Catch::Approx(1.0));
    REQUIRE(eq.constant() == Catch::Approx(3.0));
  }

  SECTION("Reaction-diffusion on non-unit mesh") {
    // dx = 2
    Mesh mesh = createCartesianGrid({0}, {6}, {3});

    Symbols s(mesh);
    auto u = s.createUnknown();
    auto [global_data, pipeline] = (u + div(grad(u)) - 5.0).create();

    double data[1024] = {};
    FVMAssembler solver(pipeline, mesh);
    LocalAssembler context(mesh, 1, data, FVMLocation::CellCenter);

    EquationMatrixSet view = solver.assembleLocalCell(context, global_data);

    REQUIRE(view.size() == 1);
    auto eq = view[0](0, 0);

    // u + Laplacian(u)
    // self = 1 - 2/dx² = 1 - 2/4 = 0.5
    // neighbors = 1/dx² = 0.25
    REQUIRE(eq.self() == Catch::Approx(0.5));
    REQUIRE(eq.neighbor(0) == Catch::Approx(0.25));
    REQUIRE(eq.neighbor(1) == Catch::Approx(0.25));
    REQUIRE(eq.constant() == Catch::Approx(-5.0));
  }
}
