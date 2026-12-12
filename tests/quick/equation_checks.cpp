#include "utils.hpp"
#include <concepts>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>

// ---- Compile time checks ----

// References of different types do not mix, and cannot be made up
static_assert(!std::is_convertible_v<CellRef, FaceRef>);
static_assert(!std::is_constructible_v<FaceRef, CellRef>);
static_assert(!std::is_default_constructible_v<CellRef>);
static_assert(!std::is_constructible_v<CellRef, int>);
static_assert(!std::is_constructible_v<CellRef, CellId>);
static_assert(std::is_convertible_v<CellRef, IndexRef>);
static_assert(!std::is_constructible_v<CellRef, IndexRef>);

// An unknown is evaluated on the item type it lives on
static_assert(std::invocable<CellUnknown, CellRef>);
static_assert(!std::invocable<CellUnknown, FaceRef>);
static_assert(!std::invocable<CellUnknown, IndexRef>);
static_assert(!std::invocable<CellUnknown, int>);

// The body of a sum takes the summed item, over a supported connectivity
using CellBody = ASTPtr (*)(const CellRef &);
using FaceBody = ASTPtr (*)(const FaceRef &);
template <typename Ref, typename Body>
concept CanSumCells = requires(Ref r, Body b) { sumCells(r, b); };
static_assert(CanSumCells<CellRef, CellBody>);
static_assert(!CanSumCells<CellRef, FaceBody>);
static_assert(!CanSumCells<FaceRef, CellBody>);
static_assert(!CanSumCells<CellRef, double (*)(const CellRef &)>);

// The unknown and the index of a system are on the same item type
template <typename U, typename R>
using Generator = ASTPtr (*)(const U &, const R &);
template <typename G>
concept IsSystem = std::constructible_from<MeshArithmetic, int, int, G>;
static_assert(IsSystem<Generator<CellUnknown, CellRef>>);
static_assert(IsSystem<Generator<FaceUnknown, FaceRef>>);
static_assert(!IsSystem<Generator<CellUnknown, FaceRef>>);

// No arithmetic on a reference
template <typename L, typename R>
concept CanDivide = requires(L l, R r) { l / r; };
static_assert(CanDivide<ASTPtr, double>);
static_assert(CanDivide<ASTPtr, ASTPtr>);
static_assert(!CanDivide<ASTPtr, CellRef>);
template <typename L, typename R>
concept CanMultiply = requires(L l, R r) { l * r; };
static_assert(!CanMultiply<ASTPtr, CellRef>);
static_assert(!CanMultiply<double, CellRef>);

// A normal is taken on a face or a node of a cell
template <typename Cell, typename Other>
concept HasNormal = requires(Cell c, Other o) { normal(c, o, 0); };
static_assert(HasNormal<CellRef, FaceRef>);
static_assert(HasNormal<CellRef, NodeRef>);
static_assert(!HasNormal<CellRef, CellRef>);
static_assert(!HasNormal<FaceRef, NodeRef>);

// A field is evaluated on the item type it is defined on
static_assert(std::invocable<const CellField, CellRef>);
static_assert(!std::invocable<const CellField, FaceRef>);
static_assert(!std::invocable<const FaceField, BoundFaceRef>);

// Only a face can be on the boundary
template <typename Ref>
concept CanBeOnBoundary = requires(
    Ref r, ASTPtr (*body)(const BoundFaceRef &)) { onBoundary(r, body); };
static_assert(CanBeOnBoundary<FaceRef>);
static_assert(!CanBeOnBoundary<CellRef>);

// A Neumann condition must be explicit
static_assert(!std::is_convertible_v<BoundFaceField, Neumann>);

// ---- Runtime checks ----

template <typename Generator>
static auto assembleIn1D(size_t size, Generator generator) {
  Mesh mesh = createCartesianGrid({0}, {2}, {2});
  return assemble(mesh, size, generator);
}

#define CHECK_INVALID(size, expr)                                              \
  CHECK_THROWS_AS(                                                             \
      assembleIn1D(                                                            \
          size,                                                                \
          [&]([[maybe_unused]] const CellUnknown &u,                           \
              [[maybe_unused]] const CellRef &j) -> ASTPtr { return expr; }),  \
      std::invalid_argument)

TEST_CASE("Malformed equations are rejected", "[equation][checks]") {
  // Sizes
  CHECK_INVALID(0, u(j));
  CHECK_INVALID(2, u(j, 2));
  CHECK_INVALID(2, u(j) + matrix({{1}, {2}, {3}}));
  CHECK_INVALID(2, (matrix({{1, 2, 3}, {4, 5, 6}}) * u(j)));
  CHECK_INVALID(2, (matrix({{1, 2}}) * u(j)));
  CHECK_INVALID(2, u(j, 0));
  CHECK_INVALID(2, (matrix({{1, 2}, {3}}) * u(j)));
  CHECK_INVALID(1, matrix({}));

  // Non linear terms
  CHECK_INVALID(1, u(j, 0) * u(j, 0));
  CHECK_INVALID(1, u(j) * sumCells(j, [&](const CellRef &k) { return u(k); }));
  CHECK_INVALID(1, sin(u(j)));
  CHECK_INVALID(1, cos(u(j)));
  CHECK_INVALID(1, 1 / u(j));

  // Values
  CHECK_INVALID(1, u(j) / 0.0);
  CHECK_INVALID(1, u(j) / scalar(0));
  CHECK_INVALID(1, u(j) * std::numeric_limits<double>::quiet_NaN());
  CHECK_INVALID(1, u(j) + std::numeric_limits<double>::infinity());
  CHECK_INVALID(1, ASTPtr());
  CHECK_INVALID(1, u(j) + ASTPtr());

  // A row without any unknown
  CHECK_INVALID(1, scalar(3));
  CHECK_INVALID(2, (matrix({{1, 0}, {0, 0}}) * u(j)));

  // Unsupported operations
  CHECK_INVALID(2, u(j) / matrix({{1}, {2}}));
  CHECK_INVALID(
      1, u(j) + sin(sumFaces(j, [](const FaceRef &f) { return volume(f); })));
  CHECK_INVALID(1,
                u(j) / sumFaces(j, [](const FaceRef &f) { return volume(f); }));
  ASTPtr sum;
  CHECK_INVALID(1,
                (sum = sumFaces(j, [](const FaceRef &f) { return volume(f); }),
                 u(j) * sum * sum));

  // Dimension
  CHECK_THROWS_AS(
      MeshArithmetic(
          4, 1, [](const CellUnknown &u, const CellRef &j) { return u(j); }),
      std::invalid_argument);
}

TEST_CASE("An index cannot escape its scope", "[equation][checks]") {
  std::optional<CellRef> leaked;
  auto body = [&](const CellRef &k) {
    leaked.emplace(k);
    return volume(k);
  };
  ASTPtr sum;
  CHECK_INVALID(1, (sum = sumCells(j, body), sum * u(*leaked)));
  CHECK_INVALID(1, (sum = sumCells(j, body), u(j) + sum + volume(*leaked)));
  // index of a previous system
  CHECK_INVALID(1, u(j) + u(*leaked));
  CHECK_INVALID(
      1, u(j) + sumCells(*leaked, [&](const CellRef &k) { return u(k); }));
}

TEST_CASE("Malformed mesh quantities are rejected", "[equation][checks]") {
  // The tested system is in 1D, there is no y
  CHECK_INVALID(
      1, sumFaces(j, [&](const FaceRef &f) { return u(j) * normal(j, f, 1); }));
  CHECK_INVALID(
      1, sumFaces(j, [&](const FaceRef &f) { return u(j) * normal(j, f, 3); }));
  CHECK_INVALID(1, u(j) * position(j, 1));
  // The faces of k are not the ones of j
  CHECK_INVALID(1, sumCells(j, [&](const CellRef &k) {
                  return sumFaces(k, [&](const FaceRef &f) {
                    return u(k) * normal(j, f, 0);
                  });
                }));
  CHECK_INVALID(1, sumCells(j, [&](const CellRef &k) {
                  return sumFaces(k, [&](const FaceRef &f) {
                    return u(k) / distanceAcross(j, f);
                  });
                }));
  CHECK_INVALID(1, sumCells(j, [&](const CellRef &k) {
                  return sumFaces(k, [&](const FaceRef &f) {
                    return acrossFace(j, f,
                                      [&](const CellRef &l) { return u(l); });
                  });
                }));
}

TEST_CASE("Misused fields are rejected", "[field][checks]") {
  Mesh mesh = createCartesianGrid({0}, {2}, {2});
  Mesh finer = createCartesianGrid({0}, {2}, {3});
  auto volumeOfCell = [](const CellRef &j) { return volume(j); };
  auto field = makeField(mesh, volumeOfCell);

  // No such row
  CHECK_INVALID(1, u(j) * field(j, 1));
  // Made on another mesh
  CHECK_THROWS_AS(assemble(finer, 1,
                           [&](const CellUnknown &u, const CellRef &j) {
                             return field(j) * u(j);
                           }),
                  std::invalid_argument);

  // The unknown of another system
  std::optional<CellUnknown> leaked;
  MeshArithmetic system(1, 1, [&](const CellUnknown &u, const CellRef &j) {
    leaked.emplace(u);
    return u(j);
  });
  CHECK_THROWS_AS(
      makeField(mesh, [&](const CellRef &j) { return (*leaked)(j); }),
      std::invalid_argument);

  // An equation is assembled, an expression is computed
  CHECK_THROWS_AS(Assembler(system).compute<ItemId::cell>(mesh),
                  std::invalid_argument);
  MeshArithmetic expression(1, volumeOfCell);
  CHECK_THROWS_AS(Assembler(expression).assemble(mesh), std::invalid_argument);
  // on the items it is written for
  CHECK_THROWS_AS(Assembler(expression).compute<ItemId::face>(mesh),
                  std::invalid_argument);

  // Not a vector
  CHECK_THROWS_AS(
      makeField(mesh, [](const CellRef &) { return matrix({{1, 2}, {3, 4}}); }),
      std::invalid_argument);

  // 2 rows on the boundary for an unknown of 3 rows
  auto boundary =
      makeField(mesh, [](const BoundFaceRef &) { return matrix({{1}, {2}}); });
  CHECK_INVALID(3, laplacian(u, j, boundary));
  CHECK_INVALID(3, laplacian(u, j, Neumann{boundary}));
}
