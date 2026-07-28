#pragma once
#include "kmock/view.hpp"
#include "pch.hpp"

namespace Kokkos {

// Deep copy between views
template <class DstDataType, class... DstProperties, class SrcDataType,
          class... SrcProperties>
void copy(const View<DstDataType, DstProperties...> &dst,
          const View<SrcDataType, SrcProperties...> &src) {
  using dst_type = View<DstDataType, DstProperties...>;
  using src_type = View<SrcDataType, SrcProperties...>;

  // Check that both views are allocated
  if (dst.data() == nullptr || src.data() == nullptr) {
    throw std::runtime_error(
        "Kokkos::copy: attempting to copy from/to unallocated View");
  }

  // Check that ranks match
  static_assert(dst_type::rank_value == src_type::rank_value,
                "Kokkos::copy: View ranks must match");

  // Check that extents match
  for (std::size_t i = 0; i < dst_type::rank_value; ++i) {
    if (dst.extent(i) != src.extent(i)) {
      throw std::runtime_error("Kokkos::copy: View extents must match");
    }
  }

  // If size is zero, nothing to do
  if (dst.size() == 0) {
    return;
  }

  // For 1D contiguous views, use memcpy for efficiency
  constexpr std::size_t rank = dst_type::rank_value;
  bool contiguous = true;
  std::size_t expected_stride = 1;

  if constexpr (rank > 0) {
    for (std::size_t i = rank; i > 0; --i) {
      if (dst.stride(i - 1) != expected_stride) {
        contiguous = false;
        break;
      }
      expected_stride *= dst.extent(i - 1);
    }
  }

  if (contiguous) {
    // Check if source is also contiguous with same layout
    bool src_contiguous = true;
    expected_stride = 1;
    for (std::size_t i = rank; i > 0; --i) {
      if (src.stride(i - 1) != expected_stride) {
        src_contiguous = false;
        break;
      }
      expected_stride *= src.extent(i - 1);
    }

    if (src_contiguous && dst.size() == src.size()) {
      // Both are contiguous - use memcpy
      std::memcpy(dst.data(), src.data(),
                  dst.size() * sizeof(typename dst_type::non_const_value_type));
      return;
    }
  }

  // Fallback: element-wise copy for non-contiguous views
  // This is a simple recursive implementation
  std::array<std::size_t, rank> indices{};
  std::array<std::size_t, rank> extents;
  for (std::size_t i = 0; i < rank; ++i) {
    extents[i] = dst.extent(i);
  }

  // Recursive lambda for multi-dimensional copy
  auto copy_recursive = [&](auto &&self, std::size_t dim) -> void {
    if (dim == rank) {
      // Compute the flat index for both source and destination
      std::size_t dst_idx = 0;
      std::size_t src_idx = 0;
      for (std::size_t i = 0; i < rank; ++i) {
        dst_idx += indices[i] * dst.stride(i);
        src_idx += indices[i] * src.stride(i);
      }
      dst.data()[dst_idx] =
          static_cast<typename dst_type::non_const_value_type>(
              src.data()[src_idx]);
      return;
    }

    for (std::size_t i = 0; i < extents[dim]; ++i) {
      indices[dim] = i;
      self(self, dim + 1);
    }
  };

  copy_recursive(copy_recursive, 0);
}

// Convenience function with consistent naming convention
template <class DstDataType, class... DstProperties, class SrcDataType,
          class... SrcProperties>
void deep_copy(const View<DstDataType, DstProperties...> &dst,
               const View<SrcDataType, SrcProperties...> &src) {
  copy(dst, src);
}

} // namespace Kokkos
