#pragma once
#include <array>
#include <cassert>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

namespace Kokkos {

template <typename T1, typename T2> using pair = std::pair<T1, T2>;

// Same sentinel idea as std::dynamic_extent / Kokkos::dynamic_extent.
inline constexpr std::size_t dynamic_extent =
    std::numeric_limits<std::size_t>::max();

struct ALL_t {
  constexpr ALL_t operator()() const noexcept { return {}; }
};
inline constexpr ALL_t ALL{};

template <class First, class Second> using pair = std::pair<First, Second>;

// Compatibility tags. This mock currently allocates contiguous LayoutRight
// storage; subviews may have arbitrary strides.
struct LayoutRight {};
struct LayoutStride {};

template <class DataType, class... Properties> class View;

namespace detail {

template <class T>
using remove_cvref_t = std::remove_cv_t<std::remove_reference_t<T>>;

template <class T>
struct pointer_depth : std::integral_constant<std::size_t, 0> {};

template <class T>
struct pointer_depth<T *>
    : std::integral_constant<std::size_t, 1 + pointer_depth<T>::value> {};

template <class T> struct remove_all_pointers {
  using type = T;
};

template <class T> struct remove_all_pointers<T *> {
  using type = typename remove_all_pointers<T>::type;
};

template <class DataType> struct view_data_traits {
private:
  using no_arrays_type = std::remove_all_extents_t<DataType>;

public:
  using scalar_type = typename remove_all_pointers<no_arrays_type>::type;
  using storage_type = std::remove_const_t<scalar_type>;

  static constexpr std::size_t rank_dynamic =
      pointer_depth<no_arrays_type>::value;
  static constexpr std::size_t rank_static = std::rank_v<DataType>;
  static constexpr std::size_t rank = rank_dynamic + rank_static;

  static_assert(rank <= 8, "This Kokkos::View mock supports ranks up to 8");
  static_assert(!std::is_pointer_v<scalar_type>,
                "Could not fully decode the View DataType");

  template <std::size_t I>
  static constexpr std::size_t raw_static_extent() noexcept {
    static_assert(I < rank, "View dimension is outside its rank");
    if constexpr (I < rank_dynamic) {
      return dynamic_extent;
    } else {
      return std::extent_v<DataType, I - rank_dynamic>;
    }
  }
};

template <class T, std::size_t Count> struct add_pointers_n {
  using type = typename add_pointers_n<T, Count - 1>::type *;
};

template <class T> struct add_pointers_n<T, 0> {
  using type = T;
};

template <class T, std::size_t... Extents> struct add_arrays;

template <class T> struct add_arrays<T> {
  using type = T;
};

template <class T, std::size_t First, std::size_t... Rest>
struct add_arrays<T, First, Rest...> {
  static_assert(First != dynamic_extent,
                "Only static extents may be encoded as C arrays");
  using inner_type = typename add_arrays<T, Rest...>::type;
  using type = inner_type[First];
};

template <std::size_t Count, class Sequence, bool Done = (Count == 0)>
struct drop_front_impl;

template <std::size_t Count, std::size_t... Values>
struct drop_front_impl<Count, std::integer_sequence<std::size_t, Values...>,
                       true> {
  using type = std::integer_sequence<std::size_t, Values...>;
};

template <std::size_t Count, std::size_t First, std::size_t... Rest>
struct drop_front_impl<
    Count, std::integer_sequence<std::size_t, First, Rest...>, false>
    : drop_front_impl<Count - 1, std::integer_sequence<std::size_t, Rest...>> {
};

template <std::size_t Count, class Sequence>
using drop_front = drop_front_impl<Count, Sequence>;

template <class T, class Sequence> struct add_arrays_from_sequence;

template <class T, std::size_t... Extents>
struct add_arrays_from_sequence<
    T, std::integer_sequence<std::size_t, Extents...>> {
  using type = typename add_arrays<T, Extents...>::type;
};

template <std::size_t... Extents>
constexpr std::size_t leading_dynamic_count() noexcept {
  constexpr std::array<std::size_t, sizeof...(Extents)> values{Extents...};
  std::size_t result = 0;
  while (result < values.size() && values[result] == dynamic_extent) {
    ++result;
  }
  return result;
}

template <class Scalar, class Sequence> struct data_type_from_extent_sequence;

template <class Scalar, std::size_t... Extents>
struct data_type_from_extent_sequence<
    Scalar, std::integer_sequence<std::size_t, Extents...>> {
  static constexpr std::size_t dynamic_count =
      leading_dynamic_count<Extents...>();

  static_assert(
      [] {
        constexpr std::array<std::size_t, sizeof...(Extents)> values{
            Extents...};
        bool seen_static = false;
        for (const std::size_t value : values) {
          if (value == dynamic_extent) {
            if (seen_static) {
              return false;
            }
          } else {
            seen_static = true;
          }
        }
        return true;
      }(),
      "Runtime View dimensions must precede compile-time dimensions");

  using pointer_type = typename add_pointers_n<Scalar, dynamic_count>::type;
  using static_sequence =
      typename drop_front<dynamic_count,
                          std::integer_sequence<std::size_t, Extents...>>::type;
  using type =
      typename add_arrays_from_sequence<pointer_type, static_sequence>::type;
};

template <class... Sequences> struct sequence_cat;

template <> struct sequence_cat<> {
  using type = std::integer_sequence<std::size_t>;
};

template <std::size_t... Values>
struct sequence_cat<std::integer_sequence<std::size_t, Values...>> {
  using type = std::integer_sequence<std::size_t, Values...>;
};

template <std::size_t... Left, std::size_t... Right, class... Rest>
struct sequence_cat<std::integer_sequence<std::size_t, Left...>,
                    std::integer_sequence<std::size_t, Right...>, Rest...>
    : sequence_cat<std::integer_sequence<std::size_t, Left..., Right...>,
                   Rest...> {};

template <class T> struct is_std_pair : std::false_type {};

template <class First, class Second>
struct is_std_pair<std::pair<First, Second>> : std::true_type {};

template <class T>
inline constexpr bool is_std_pair_v = is_std_pair<remove_cvref_t<T>>::value;

template <class T>
inline constexpr bool is_index_v = std::is_integral_v<remove_cvref_t<T>> &&
                                   !std::is_same_v<remove_cvref_t<T>, bool>;

template <class T>
inline constexpr bool is_all_v = std::is_same_v<remove_cvref_t<T>, ALL_t>;

template <class T, bool IsPair = is_std_pair_v<T>>
struct is_integral_pair : std::false_type {};

template <class T>
struct is_integral_pair<T, true>
    : std::bool_constant<is_index_v<typename remove_cvref_t<T>::first_type> &&
                         is_index_v<typename remove_cvref_t<T>::second_type>> {
};

template <class T>
inline constexpr bool is_integral_pair_v = is_integral_pair<T>::value;

template <class T>
inline constexpr bool is_valid_selector_v =
    is_index_v<T> || is_all_v<T> || is_integral_pair_v<T>;

template <class T>
inline constexpr bool selector_keeps_dimension_v = !is_index_v<T>;

template <std::size_t SourceStaticExtent, class Selector,
          bool IsIndex = is_index_v<Selector>, bool IsAll = is_all_v<Selector>>
struct selected_extent_sequence;

template <std::size_t SourceStaticExtent, class Selector, bool IsAll>
struct selected_extent_sequence<SourceStaticExtent, Selector, true, IsAll> {
  using type = std::integer_sequence<std::size_t>;
};

template <std::size_t SourceStaticExtent, class Selector>
struct selected_extent_sequence<SourceStaticExtent, Selector, false, true> {
  using type = std::integer_sequence<std::size_t, SourceStaticExtent>;
};

template <std::size_t SourceStaticExtent, class Selector>
struct selected_extent_sequence<SourceStaticExtent, Selector, false, false> {
  static_assert(is_integral_pair_v<Selector>, "Invalid subview selector");
  using type = std::integer_sequence<std::size_t, dynamic_extent>;
};

template <class DataType, class SelectorTuple, class IndexSequence>
struct raw_subview_extent_sequence;

template <class DataType, class SelectorTuple, std::size_t... Indices>
struct raw_subview_extent_sequence<DataType, SelectorTuple,
                                   std::index_sequence<Indices...>> {
  using traits = view_data_traits<DataType>;
  using type = typename sequence_cat<typename selected_extent_sequence<
      traits::template raw_static_extent<Indices>(),
      std::tuple_element_t<Indices, SelectorTuple>>::type...>::type;
};

template <class Sequence> struct normalize_extent_sequence;

template <std::size_t... Extents>
struct normalize_extent_sequence<
    std::integer_sequence<std::size_t, Extents...>> {
private:
  static constexpr std::array<std::size_t, sizeof...(Extents)> values{
      Extents...};

  static constexpr std::size_t dynamic_prefix_size() noexcept {
    std::size_t result = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
      if (values[i] == dynamic_extent) {
        result = i + 1;
      }
    }
    return result;
  }

  static constexpr std::size_t dynamic_prefix = dynamic_prefix_size();

  template <std::size_t... Indices>
  static auto make(std::index_sequence<Indices...>)
      -> std::integer_sequence<std::size_t,
                               (Indices < dynamic_prefix ? dynamic_extent
                                                         : values[Indices])...>;

public:
  using type = decltype(make(std::make_index_sequence<sizeof...(Extents)>{}));
};

template <class DataType, class... Selectors> struct subview_data_type {
  using selector_tuple = std::tuple<remove_cvref_t<Selectors>...>;
  using raw_sequence = typename raw_subview_extent_sequence<
      DataType, selector_tuple,
      std::make_index_sequence<sizeof...(Selectors)>>::type;
  using normalized_sequence =
      typename normalize_extent_sequence<raw_sequence>::type;
  using scalar_type = typename view_data_traits<DataType>::scalar_type;
  using type =
      typename data_type_from_extent_sequence<scalar_type,
                                              normalized_sequence>::type;
};

inline std::size_t checked_multiply(std::size_t left, std::size_t right) {
  if (left != 0 && right > std::numeric_limits<std::size_t>::max() / left) {
    throw std::length_error("Kokkos::View extent product overflows size_t");
  }
  return left * right;
}

template <class Integer>
std::size_t checked_nonnegative(Integer value, const char *what) {
  static_assert(is_index_v<Integer>, "Expected a non-bool integral value");
  if constexpr (std::is_signed_v<remove_cvref_t<Integer>>) {
    if (value < 0) {
      throw std::out_of_range(what);
    }
  }
  return static_cast<std::size_t>(value);
}

struct view_access {
  template <class ViewType>
  static const typename ViewType::owner_type &owner(const ViewType &view) {
    return view.owner_;
  }

  template <class ViewType>
  static ViewType
  make_subview(const typename ViewType::owner_type &owner,
               typename ViewType::pointer_type data,
               const std::array<std::size_t, ViewType::rank_value> &extents,
               const std::array<std::size_t, ViewType::rank_value> &strides) {
    return ViewType(typename ViewType::subview_ctor_tag{}, owner, data, extents,
                    strides);
  }
};

} // namespace detail

template <class DataType, class... Properties> class View {
  using decoded_type = detail::view_data_traits<DataType>;

public:
  using data_type = DataType;
  using value_type = typename decoded_type::scalar_type;
  using non_const_value_type = std::remove_const_t<value_type>;
  using pointer_type = value_type *;
  using reference_type = value_type &;
  using size_type = std::size_t;

  static constexpr std::size_t rank_value = decoded_type::rank;
  static constexpr std::size_t rank_dynamic_value = decoded_type::rank_dynamic;

  // std::integral_constant is callable, so all of these work:
  //   ViewType::rank, ViewType::rank(), view.rank()
  static constexpr std::integral_constant<std::size_t, rank_value> rank{};
  static constexpr std::integral_constant<std::size_t, rank_dynamic_value>
      rank_dynamic{};

  using owner_type = std::shared_ptr<non_const_value_type[]>;

private:
  struct subview_ctor_tag {};
  friend struct detail::view_access;

  owner_type owner_{};
  pointer_type data_ = nullptr;
  std::array<std::size_t, rank_value> extents_{};
  std::array<std::size_t, rank_value> strides_{};

  template <class... Dimensions>
  void initialize_extents(Dimensions... dimensions) {
    static_assert(sizeof...(Dimensions) == rank_dynamic_value ||
                      sizeof...(Dimensions) == rank_value,
                  "The View constructor needs either rank_dynamic() extents "
                  "or rank() extents");
    static_assert((detail::is_index_v<Dimensions> && ...),
                  "View extents must be non-bool integral values");

    std::array<std::size_t, sizeof...(Dimensions)> provided_extents{
        detail::checked_nonnegative(dimensions,
                                    "A View extent cannot be negative")...};

    if constexpr (sizeof...(Dimensions) == rank_dynamic_value) {
      for (std::size_t i = 0; i < rank_dynamic_value; ++i) {
        extents_[i] = provided_extents[i];
      }
      initialize_static_extents(
          std::make_index_sequence<decoded_type::rank_static>{});
    } else {
      for (std::size_t i = 0; i < rank_value; ++i) {
        extents_[i] = provided_extents[i];
      }
      validate_static_extents(
          std::make_index_sequence<decoded_type::rank_static>{});
    }

    initialize_layout_right_strides();
  }

  template <std::size_t... Indices>
  void initialize_static_extents(std::index_sequence<Indices...>) noexcept {
    ((extents_[rank_dynamic_value + Indices] =
          std::extent_v<DataType, Indices>),
     ...);
  }

  template <std::size_t... Indices>
  void validate_static_extents(std::index_sequence<Indices...>) const {
    const bool all_match = ((extents_[rank_dynamic_value + Indices] ==
                             std::extent_v<DataType, Indices>) &&
                            ...);
    if (!all_match) {
      throw std::invalid_argument(
          "Constructor extents for compile-time View dimensions must match "
          "the DataType");
    }
  }

  void initialize_layout_right_strides() {
    if constexpr (rank_value > 0) {
      strides_[rank_value - 1] = 1;
      for (std::size_t i = rank_value - 1; i > 0; --i) {
        strides_[i - 1] = detail::checked_multiply(strides_[i], extents_[i]);
      }
    }
  }

  std::size_t logical_size() const {
    if (data_ == nullptr) {
      return 0;
    }
    std::size_t result = 1;
    for (const std::size_t extent_value : extents_) {
      result = detail::checked_multiply(result, extent_value);
    }
    return result;
  }

  View(subview_ctor_tag, owner_type owner, pointer_type data,
       const std::array<std::size_t, rank_value> &extents,
       const std::array<std::size_t, rank_value> &strides)
      : owner_(std::move(owner)), data_(data), extents_(extents),
        strides_(strides) {}

public:
  View() = default;
  View(const View &) = default;
  View(View &&) noexcept = default;
  View &operator=(const View &) = default;
  View &operator=(View &&) noexcept = default;
  ~View() = default;

  template <class... Dimensions>
  explicit View(std::string_view /*label*/, Dimensions... dimensions) {
    initialize_extents(dimensions...);
    const std::size_t allocation_size = [](const auto &extents) {
      std::size_t result = 1;
      for (const std::size_t extent_value : extents) {
        result = detail::checked_multiply(result, extent_value);
      }
      return result;
    }(extents_);

    if (allocation_size != 0) {
      owner_ = owner_type(new non_const_value_type[allocation_size](),
                          std::default_delete<non_const_value_type[]>{});
      data_ = owner_.get();
    }
  }

  template <class FirstDimension, class... Dimensions,
            std::enable_if_t<detail::is_index_v<FirstDimension> &&
                                 (detail::is_index_v<Dimensions> && ...),
                             int> = 0>
  explicit View(FirstDimension first_dimension, Dimensions... dimensions)
      : View(std::string_view{}, first_dimension, dimensions...) {}

  // Lightweight unmanaged-view constructor, useful when replacing existing
  // Kokkos code that wraps externally owned host memory.
  template <class... Dimensions>
  explicit View(pointer_type pointer, Dimensions... dimensions)
      : data_(pointer) {
    initialize_extents(dimensions...);
  }

  constexpr std::size_t extent(std::size_t dimension) const noexcept {
    return dimension < rank_value ? extents_[dimension] : 1;
  }

  template <std::size_t Dimension>
  constexpr std::size_t extent() const noexcept {
    static_assert(Dimension < rank_value,
                  "View::extent<Dimension>() exceeds the View rank");
    return extents_[Dimension];
  }

  static constexpr std::size_t static_extent(std::size_t dimension) noexcept {
    if (dimension >= rank_value) {
      return 1;
    }
    return static_extent_impl(dimension,
                              std::make_index_sequence<rank_value>{});
  }

  constexpr std::size_t stride(std::size_t dimension) const {
    if (dimension >= rank_value) {
      throw std::out_of_range("View stride dimension exceeds rank");
    }
    return strides_[dimension];
  }

  std::size_t size() const { return logical_size(); }

  constexpr pointer_type data() const noexcept { return data_; }

  template <class... Indices>
  reference_type operator()(Indices... indices) const {
    static_assert(sizeof...(Indices) == rank_value,
                  "View indexing needs exactly rank() indices");
    static_assert((detail::is_index_v<Indices> && ...),
                  "View indices must be non-bool integral values");

    std::array<std::size_t, rank_value> converted{detail::checked_nonnegative(
        indices, "A View index cannot be negative")...};
    std::size_t offset = 0;
    for (std::size_t i = 0; i < rank_value; ++i) {
      if (converted[i] >= extents_[i]) {
        throw std::out_of_range("View index exceeds extent");
      }
      offset += converted[i] * strides_[i];
    }
    return data_[offset];
  }

private:
  template <std::size_t... Indices>
  static constexpr std::size_t
  static_extent_impl(std::size_t dimension,
                     std::index_sequence<Indices...>) noexcept {
    constexpr std::array<std::size_t, rank_value> values{
        (decoded_type::template raw_static_extent<Indices>() == dynamic_extent
             ? 0
             : decoded_type::template raw_static_extent<Indices>())...};
    return values[dimension];
  }
};

template <class DataType, class... Properties>
constexpr std::integral_constant<std::size_t,
                                 View<DataType, Properties...>::rank_value>
    View<DataType, Properties...>::rank;

template <class DataType, class... Properties>
constexpr std::integral_constant<
    std::size_t, View<DataType, Properties...>::rank_dynamic_value>
    View<DataType, Properties...>::rank_dynamic;

template <class T> struct is_view : std::false_type {};

template <class DataType, class... Properties>
struct is_view<View<DataType, Properties...>> : std::true_type {};

template <class T>
inline constexpr bool is_view_v = is_view<detail::remove_cvref_t<T>>::value;

template <class DataType, class... Properties>
constexpr unsigned rank(const View<DataType, Properties...> &) noexcept {
  return static_cast<unsigned>(View<DataType, Properties...>::rank_value);
}

template <class DataType, class... Properties, class... Selectors>
auto subview(const View<DataType, Properties...> &source,
             Selectors &&...selectors) {
  using source_type = View<DataType, Properties...>;
  static_assert(sizeof...(Selectors) == source_type::rank_value,
                "subview requires one selector for each source dimension");
  static_assert((detail::is_valid_selector_v<Selectors> && ...),
                "A subview selector must be an integral index, Kokkos::ALL, "
                "or an integral std::pair [begin,end)");

  using output_data_type =
      typename detail::subview_data_type<DataType, Selectors...>::type;
  using output_type = View<output_data_type, Properties...>;

  constexpr std::size_t output_rank = output_type::rank_value;
  std::array<std::size_t, output_rank> output_extents{};
  std::array<std::size_t, output_rank> output_strides{};

  std::size_t offset = 0;
  std::size_t output_dimension = 0;
  auto selector_tuple =
      std::forward_as_tuple(std::forward<Selectors>(selectors)...);

  auto process_selector = [&](std::size_t dimension, const auto &selector) {
    using selector_type = detail::remove_cvref_t<decltype(selector)>;

    if constexpr (detail::is_index_v<selector_type>) {
      const std::size_t index = detail::checked_nonnegative(
          selector, "A subview index cannot be negative");
      if (index >= source.extent(dimension)) {
        throw std::out_of_range("Subview index exceeds source extent");
      }
      offset += index * source.stride(dimension);
    } else if constexpr (detail::is_all_v<selector_type>) {
      output_extents[output_dimension] = source.extent(dimension);
      output_strides[output_dimension] = source.stride(dimension);
      ++output_dimension;
    } else {
      const std::size_t begin = detail::checked_nonnegative(
          selector.first, "A subview range begin cannot be negative");
      const std::size_t end = detail::checked_nonnegative(
          selector.second, "A subview range end cannot be negative");
      if (begin > end || end > source.extent(dimension)) {
        throw std::out_of_range(
            "Subview range must satisfy 0 <= begin <= end <= extent");
      }
      offset += begin * source.stride(dimension);
      output_extents[output_dimension] = end - begin;
      output_strides[output_dimension] = source.stride(dimension);
      ++output_dimension;
    }
  };

  std::size_t source_dimension = 0;
  std::apply(
      [&](const auto &...selector_values) {
        (process_selector(source_dimension++, selector_values), ...);
      },
      selector_tuple);

  typename output_type::pointer_type output_data = nullptr;
  if (source.data() != nullptr) {
    output_data = source.data() + offset;
  }

  return detail::view_access::make_subview<output_type>(
      detail::view_access::owner(source), output_data, output_extents,
      output_strides);
}

template <class ViewType, class... Selectors>
using Subview =
    decltype(subview(std::declval<ViewType>(), std::declval<Selectors>()...));

} // namespace Kokkos
