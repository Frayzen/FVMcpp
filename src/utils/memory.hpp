#pragma once

#include <Kokkos_Core.hpp>

/*
 * The code runs in two places, that do not have the same memory when Kokkos
 * uses a GPU:
 * - the host (CPU), that can only read a HostView
 * - the device, in the kernels (Kokkos::parallel_for...), that can only read a
 *   DeviceView
 *
 * Without GPU both are the same type and the same memory: mixing them up still
 * works, so be careful. See the chapter "Running on a GPU" of the
 * documentation.
 *
 * The layout is the same on both sides, otherwise the copies would not be
 * possible.
 */
using DeviceMemory = Kokkos::DefaultExecutionSpace::memory_space;

template <typename DataType>
using HostView = Kokkos::View<DataType, Kokkos::LayoutRight, Kokkos::HostSpace>;

template <typename DataType>
using DeviceView = Kokkos::View<DataType, Kokkos::LayoutRight, DeviceMemory>;

/*
 * Values of a view in the other memory. They are only copied if it is a
 * different one, so the result must be considered as read only: writing in it
 * may or may not change the original.
 *
 * With FVM_SEPARATE_MEMORY they are always copied, even without GPU: a copy
 * that is missing then gives wrong results, as it would on a GPU.
 */
template <typename DataType>
DeviceView<DataType> toDevice(const HostView<DataType> &view) {
#ifdef FVM_SEPARATE_MEMORY
  auto res = Kokkos::create_mirror(DeviceMemory(), view);
  Kokkos::deep_copy(res, view);
  return res;
#else
  return Kokkos::create_mirror_view_and_copy(DeviceMemory(), view);
#endif
}

template <typename DataType>
HostView<DataType> toHost(const DeviceView<DataType> &view) {
  // The kernels that fill the view may still be running
  Kokkos::fence();
#ifdef FVM_SEPARATE_MEMORY
  auto res = Kokkos::create_mirror(Kokkos::HostSpace(), view);
  Kokkos::deep_copy(res, view);
  return res;
#else
  return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view);
#endif
}
