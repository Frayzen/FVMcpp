#include <Kokkos_Core.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_all.hpp>
#include <catch2/matchers/catch_matchers_vector.hpp>

#include <catch2/catch_approx.hpp>

using namespace Kokkos;

using Dynamic3D = Kokkos::View<int ***>;
using Mixed3D = Kokkos::View<double *[3][4]>;

static_assert(Dynamic3D::rank == 3);
static_assert(Dynamic3D::rank() == 3);
static_assert(Dynamic3D::rank_dynamic == 3);
static_assert(Dynamic3D::rank_dynamic() == 3);
static_assert(Dynamic3D::static_extent(0) == 0);
static_assert(Dynamic3D::static_extent(3) == 1);

static_assert(Mixed3D::rank == 3);
static_assert(Mixed3D::rank_dynamic == 1);
static_assert(Mixed3D::static_extent(0) == 0);
static_assert(Mixed3D::static_extent(1) == 3);
static_assert(Mixed3D::static_extent(2) == 4);

static_assert(Kokkos::is_view_v<Dynamic3D>);
static_assert(Kokkos::is_view_v<const Dynamic3D &>);
static_assert(!Kokkos::is_view_v<int>);

using Matrix = Kokkos::View<int **>;
using RowSubview = Kokkos::Subview<Matrix, int, Kokkos::ALL_t>;
using ColumnSubview = Kokkos::Subview<Matrix, Kokkos::ALL_t, int>;
using RangeSubview =
    Kokkos::Subview<Matrix, Kokkos::ALL_t, std::pair<int, int>>;

static_assert(std::is_same_v<typename RowSubview::data_type, int *>);
static_assert(std::is_same_v<typename ColumnSubview::data_type, int *>);
static_assert(std::is_same_v<typename RangeSubview::data_type, int **>);

void fill_with_coordinates(Dynamic3D &view) {
  for (std::size_t i = 0; i < view.extent(0); ++i) {
    for (std::size_t j = 0; j < view.extent(1); ++j) {
      for (std::size_t k = 0; k < view.extent(2); ++k) {
        view(i, j, k) = static_cast<int>(100 * i + 10 * j + k);
      }
    }
  }
}

TEST_CASE("Kokkos View tests") {

  SECTION("A default constructed view is empty", "[view][constructor]") {
    Kokkos::View<int **> view;

    REQUIRE(view.data() == nullptr);
    REQUIRE(view.size() == 0);
    REQUIRE(view.extent(0) == 0);
    REQUIRE(view.extent(1) == 0);
    REQUIRE(view.extent(2) == 1);
    REQUIRE(Kokkos::rank(view) == 2);
  }

  SECTION("A scalar view allocates one value", "[view][constructor][rank0]") {
    Kokkos::View<int> scalar("scalar");

    STATIC_REQUIRE(decltype(scalar)::rank() == 0);
    REQUIRE(scalar.data() != nullptr);
    REQUIRE(scalar.size() == 1);
    REQUIRE(scalar.extent(0) == 1);
    REQUIRE(*scalar.data() == 0);

    *scalar.data() = 17;
    REQUIRE(*scalar.data() == 17);
  }

  SECTION("A dynamic view exposes LayoutRight metadata",
          "[view][constructor][extent][stride]") {
    Dynamic3D view("dynamic", 2, 3, 4);

    REQUIRE(view.data() != nullptr);
    REQUIRE(view.rank() == 3);
    REQUIRE(view.extent(0) == 2);
    REQUIRE(view.extent<1>() == 3);
    REQUIRE(view.extent(2) == 4);
    REQUIRE(view.extent(3) == 1);
    REQUIRE(view.size() == 24);
    REQUIRE(view.stride(0) == 12);
    REQUIRE(view.stride(1) == 4);
    REQUIRE(view.stride(2) == 1);
  }

  SECTION("Managed storage is value initialized and indexable",
          "[view][data][indexing]") {
    Kokkos::View<int **> view("matrix", 2, 3);

    for (std::size_t i = 0; i < view.size(); ++i) {
      REQUIRE(view.data()[i] == 0);
    }

    view(1, 2) = 42;
    REQUIRE(view(1, 2) == 42);
    REQUIRE(view.data()[5] == 42);
  }

  SECTION("Static dimensions can be omitted from constructor arguments",
          "[view][constructor][static-extent]") {
    Mixed3D view("mixed", 5);

    REQUIRE(view.extent(0) == 5);
    REQUIRE(view.extent(1) == 3);
    REQUIRE(view.extent(2) == 4);
    REQUIRE(view.size() == 60);
    REQUIRE(view.stride(0) == 12);
    REQUIRE(view.stride(1) == 4);
    REQUIRE(view.stride(2) == 1);
  }

  SECTION("Static dimensions can also be supplied and validated",
          "[view][constructor][static-extent]") {
    REQUIRE_NOTHROW(Mixed3D("matching", 5, 3, 4));
    REQUIRE_THROWS_AS(Mixed3D("bad-middle", 5, 2, 4), std::invalid_argument);
    REQUIRE_THROWS_AS(Mixed3D("bad-tail", 5, 3, 5), std::invalid_argument);
  }

  SECTION("A view can wrap externally owned storage",
          "[view][unmanaged][data]") {
    int storage[6] = {0, 1, 2, 3, 4, 5};
    Kokkos::View<int **> view(storage, 2, 3);

    REQUIRE(view.data() == storage);
    REQUIRE(view.size() == 6);
    REQUIRE(view(1, 2) == 5);

    view(0, 1) = 99;
    REQUIRE(storage[1] == 99);
  }

  SECTION("Const data types expose const access", "[view][const]") {
    using ConstView = Kokkos::View<const int *>;

    STATIC_REQUIRE(std::is_same_v<typename ConstView::value_type, const int>);
    STATIC_REQUIRE(
        std::is_same_v<typename ConstView::pointer_type, const int *>);
    STATIC_REQUIRE(
        std::is_same_v<typename ConstView::reference_type, const int &>);

    int storage[3] = {4, 5, 6};
    ConstView view(storage, 3);
    REQUIRE(view(1) == 5);
  }

  SECTION("Zero-sized views do not allocate", "[view][constructor][zero]") {
    Kokkos::View<int **> view("empty", 0, 7);

    REQUIRE(view.data() == nullptr);
    REQUIRE(view.size() == 0);
    REQUIRE(view.extent(0) == 0);
    REQUIRE(view.extent(1) == 7);
    REQUIRE(view.stride(0) == 7);
    REQUIRE(view.stride(1) == 1);
  }

  SECTION("Invalid extents and indices throw", "[view][error]") {
    REQUIRE_THROWS_AS(Kokkos::View<int *>("negative", -1), std::out_of_range);

    REQUIRE_THROWS_AS(
        Kokkos::View<int **>("overflow",
                             std::numeric_limits<std::size_t>::max(), 2),
        std::length_error);

    Kokkos::View<int **> view("matrix", 2, 3);

    REQUIRE_THROWS_AS(view.stride(2), std::out_of_range);
    REQUIRE_THROWS_AS(view(-1, 0), std::out_of_range);
    REQUIRE_THROWS_AS(view(2, 0), std::out_of_range);
    REQUIRE_THROWS_AS(view(0, 3), std::out_of_range);
  }

  SECTION("ALL creates a full alias with unchanged strides",
          "[subview][all][alias]") {
    Dynamic3D source("source", 2, 3, 4);
    fill_with_coordinates(source);

    auto view =
        Kokkos::subview(source, Kokkos::ALL, Kokkos::ALL(), Kokkos::ALL);

    STATIC_REQUIRE(decltype(view)::rank() == 3);
    STATIC_REQUIRE(std::is_same_v<typename decltype(view)::data_type, int ***>);

    REQUIRE(view.data() == source.data());
    REQUIRE(view.size() == source.size());

    for (std::size_t dimension = 0; dimension < 3; ++dimension) {
      REQUIRE(view.extent(dimension) == source.extent(dimension));
      REQUIRE(view.stride(dimension) == source.stride(dimension));
    }

    view(1, 2, 3) = 999;
    REQUIRE(source(1, 2, 3) == 999);
  }

  SECTION("Integer selectors drop dimensions and ranges retain them",
          "[subview][index][range][stride]") {
    Dynamic3D source("source", 2, 3, 4);
    fill_with_coordinates(source);

    auto view = Kokkos::subview(source, 1, Kokkos::ALL,
                                std::pair<std::size_t, std::size_t>{1, 4});

    STATIC_REQUIRE(decltype(view)::rank() == 2);
    STATIC_REQUIRE(decltype(view)::rank_dynamic() == 2);
    STATIC_REQUIRE(std::is_same_v<typename decltype(view)::data_type, int **>);

    REQUIRE(view.data() == &source(1, 0, 1));
    REQUIRE(view.extent(0) == 3);
    REQUIRE(view.extent(1) == 3);
    REQUIRE(view.size() == 9);
    REQUIRE(view.stride(0) == 4);
    REQUIRE(view.stride(1) == 1);
    REQUIRE(view(2, 2) == 123);
  }

  SECTION("A non-contiguous column keeps the parent stride",
          "[subview][stride][non-contiguous]") {
    Kokkos::View<int **> matrix("matrix", 4, 5);

    for (std::size_t row = 0; row < matrix.extent(0); ++row) {
      for (std::size_t column = 0; column < matrix.extent(1); ++column) {
        matrix(row, column) = static_cast<int>(10 * row + column);
      }
    }

    auto column = Kokkos::subview(matrix, Kokkos::ALL, 2);

    STATIC_REQUIRE(decltype(column)::rank() == 1);
    REQUIRE(column.data() == &matrix(0, 2));
    REQUIRE(column.extent(0) == 4);
    REQUIRE(column.stride(0) == 5);
    REQUIRE(column.size() == 4);
    REQUIRE(column(3) == 32);

    column(1) = -7;
    REQUIRE(matrix(1, 2) == -7);
  }

  SECTION("Nested subviews accumulate offsets and preserve strides",
          "[subview][nested][stride]") {
    Dynamic3D source("source", 3, 4, 5);
    fill_with_coordinates(source);

    auto slab =
        Kokkos::subview(source, std::pair{1, 3}, Kokkos::ALL, std::pair{1, 5});
    auto line = Kokkos::subview(slab, 1, 2, Kokkos::ALL);

    STATIC_REQUIRE(decltype(line)::rank() == 1);
    REQUIRE(line.data() == &source(2, 2, 1));
    REQUIRE(line.extent(0) == 4);
    REQUIRE(line.stride(0) == 1);
    REQUIRE(line(3) == source(2, 2, 4));
  }

  SECTION("Subview type deduction preserves static extents when possible",
          "[subview][static-extent][type]") {
    Mixed3D source("mixed", 5);

    auto fixed_tail = Kokkos::subview(source, Kokkos::ALL, 1, Kokkos::ALL());
    STATIC_REQUIRE(
        std::is_same_v<typename decltype(fixed_tail)::data_type, double *[4]>);
    STATIC_REQUIRE(decltype(fixed_tail)::rank() == 2);
    STATIC_REQUIRE(decltype(fixed_tail)::rank_dynamic() == 1);
    STATIC_REQUIRE(decltype(fixed_tail)::static_extent(1) == 4);
    REQUIRE(fixed_tail.extent(0) == 5);
    REQUIRE(fixed_tail.extent(1) == 4);
    REQUIRE(fixed_tail.stride(0) == 12);
    REQUIRE(fixed_tail.stride(1) == 1);

    auto fixed_only = Kokkos::subview(source, 2, Kokkos::ALL, Kokkos::ALL);
    STATIC_REQUIRE(
        std::is_same_v<typename decltype(fixed_only)::data_type, double[3][4]>);
    STATIC_REQUIRE(decltype(fixed_only)::rank_dynamic() == 0);
    REQUIRE(fixed_only.extent(0) == 3);
    REQUIRE(fixed_only.extent(1) == 4);

    auto ranged = Kokkos::subview(fixed_only, Kokkos::ALL,
                                  Kokkos::pair<std::size_t, std::size_t>{1, 3});
    STATIC_REQUIRE(
        std::is_same_v<typename decltype(ranged)::data_type, double **>);
    REQUIRE(ranged.extent(0) == 3);
    REQUIRE(ranged.extent(1) == 2);
    REQUIRE(ranged.stride(0) == 4);
    REQUIRE(ranged.stride(1) == 1);
  }

  SECTION("Subview properties are preserved", "[subview][properties][type]") {
    using Source = Kokkos::View<int **, Kokkos::LayoutRight>;
    Source source("source", 2, 3);

    auto row = Kokkos::subview(source, 1, Kokkos::ALL);

    STATIC_REQUIRE(std::is_same_v<decltype(row),
                                  Kokkos::View<int *, Kokkos::LayoutRight>>);
    REQUIRE(row.extent(0) == 3);
  }

  SECTION("A managed subview keeps the allocation alive",
          "[subview][ownership]") {
    Kokkos::View<int *> survivor;

    {
      Kokkos::View<int **> owner("owner", 2, 2);
      owner(1, 0) = 42;
      owner(1, 1) = 43;
      survivor = Kokkos::subview(owner, 1, Kokkos::ALL);
    }

    REQUIRE(survivor.data() != nullptr);
    REQUIRE(survivor.extent(0) == 2);
    REQUIRE(survivor(0) == 42);
    REQUIRE(survivor(1) == 43);
  }

  SECTION("An unmanaged subview aliases the external allocation",
          "[subview][unmanaged][alias]") {
    int storage[12]{};
    Kokkos::View<int **> matrix(storage, 3, 4);

    auto row = Kokkos::subview(matrix, 2, Kokkos::ALL);
    row(1) = 77;

    REQUIRE(row.data() == storage + 8);
    REQUIRE(storage[9] == 77);
  }

  SECTION("Empty subview ranges are valid", "[subview][range][zero]") {
    Kokkos::View<int **> source("source", 3, 4);

    auto empty = Kokkos::subview(source, Kokkos::ALL, std::pair{2, 2});

    REQUIRE(empty.data() == &source(0, 2));
    REQUIRE(empty.extent(0) == 3);
    REQUIRE(empty.extent(1) == 0);
    REQUIRE(empty.size() == 0);
    REQUIRE(empty.stride(0) == 4);
    REQUIRE(empty.stride(1) == 1);
  }

  SECTION("Subview rejects invalid indices and ranges", "[subview][error]") {
    Kokkos::View<int **> source("source", 2, 3);

    REQUIRE_THROWS_AS(Kokkos::subview(source, -1, Kokkos::ALL),
                      std::out_of_range);
    REQUIRE_THROWS_AS(Kokkos::subview(source, 2, Kokkos::ALL),
                      std::out_of_range);
    REQUIRE_THROWS_AS(Kokkos::subview(source, Kokkos::ALL, std::pair{-1, 2}),
                      std::out_of_range);
    REQUIRE_THROWS_AS(Kokkos::subview(source, Kokkos::ALL, std::pair{2, 1}),
                      std::out_of_range);
    REQUIRE_THROWS_AS(Kokkos::subview(source, Kokkos::ALL, std::pair{1, 4}),
                      std::out_of_range);
  }

  SECTION("Subviewing a default view remains empty", "[subview][empty]") {
    Kokkos::View<int **> source;
    auto view = Kokkos::subview(source, Kokkos::ALL, Kokkos::ALL);

    REQUIRE(view.data() == nullptr);
    REQUIRE(view.extent(0) == 0);
    REQUIRE(view.extent(1) == 0);
    REQUIRE(view.size() == 0);
  }

  SECTION("A rank-zero subview aliases its scalar source", "[subview][rank0]") {
    Kokkos::View<int> source("source");
    *source.data() = 88;

    auto view = Kokkos::subview(source);

    STATIC_REQUIRE(decltype(view)::rank() == 0);
    REQUIRE(view.data() == source.data());
    REQUIRE(view.size() == 1);
    REQUIRE(*view.data() == 88);
  }
}
