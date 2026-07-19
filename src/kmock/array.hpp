#include <cstddef>
#include <type_traits>
namespace Kokkos {

template <class T, size_t N> struct Array {
public:
  /**
   * The elements of this C array shall not be accessed directly. The data
   * member has to be declared public to enable aggregate initialization as for
   * std::array. We mark it as private in the documentation.
   * @private
   */
  T m_internal_implementation_private_member_data[N];

public:
  using reference = T &;
  using const_reference = std::add_const_t<T> &;
  using size_type = size_t;
  using difference_type = ptrdiff_t;
  using value_type = T;
  using pointer = T *;
  using const_pointer = std::add_const_t<T> *;

  inline static constexpr size_type size() { return N; }
  inline static constexpr bool empty() { return false; }
  inline constexpr size_type max_size() const { return N; }

  template <typename iType>
  inline constexpr reference operator[](const iType &i) {
    static_assert((std::is_integral_v<iType> || std::is_enum_v<iType>),
                  "Must be integral argument");
    KOKKOS_ARRAY_BOUNDS_CHECK(i, N);
    return m_internal_implementation_private_member_data[i];
  }

  template <typename iType>
  inline constexpr const_reference operator[](const iType &i) const {
    static_assert((std::is_integral_v<iType> || std::is_enum_v<iType>),
                  "Must be integral argument");
    KOKKOS_ARRAY_BOUNDS_CHECK(i, N);
    return m_internal_implementation_private_member_data[i];
  }

  inline constexpr pointer data() {
    return &m_internal_implementation_private_member_data[0];
  }
  inline constexpr const_pointer data() const {
    return &m_internal_implementation_private_member_data[0];
  }

  friend constexpr bool operator==(Array const &lhs,
                                   Array const &rhs) noexcept {
    for (size_t i = 0; i != N; ++i)
      if (lhs[i] != rhs[i])
        return false;
    return true;
  }

  friend constexpr bool operator!=(Array const &lhs,
                                   Array const &rhs) noexcept {
    return !(lhs == rhs);
  }
};

} // namespace Kokkos
