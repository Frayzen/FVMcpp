#pragma once

/*
 * NOT the real Kokkos: only what is needed to compile the kernels for an NVIDIA
 * GPU with clang, without a GPU nor CUDA (see CheckGpu.cmake). Nothing is meant
 * to be executed.
 *
 * Unlike in the real one, the memory of a view is part of the checks: the values
 * of a HostView can only be read by the host, and the ones of a DeviceView by the
 * device. Kokkos only detects it when running on a GPU.
 */
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <type_traits>

#define __host__ __attribute__((host))
#define __device__ __attribute__((device))
#define __global__ __attribute__((global))

// What clang needs to start a kernel
struct dim3 {
  unsigned x, y, z;
  __host__ __device__ dim3(unsigned x) : x(x), y(1), z(1) {}
};
extern "C" int __cudaPushCallConfiguration(dim3, dim3, size_t = 0,
                                           void * = nullptr);
extern "C" int cudaConfigureCall(dim3, dim3, size_t = 0, void * = nullptr);

#define KOKKOS_FUNCTION __host__ __device__
#define KOKKOS_INLINE_FUNCTION inline __host__ __device__
#define KOKKOS_LAMBDA [=] __host__ __device__
#define KOKKOS_ASSERT(...)                                                     \
  {                                                                            \
    if (!(__VA_ARGS__))                                                        \
      Kokkos::abort(#__VA_ARGS__);                                             \
  }

namespace Kokkos {
struct LayoutRight {};
struct HostSpace {};
struct GpuSpace {};
struct DefaultExecutionSpace {
  using memory_space = GpuSpace;
};
struct ALL_t {
  KOKKOS_FUNCTION constexpr ALL_t operator()() const { return {}; }
};
#define ALL ALL_t()

KOKKOS_FUNCTION void abort(const char *);
KOKKOS_FUNCTION double sqrt(double);
KOKKOS_FUNCTION double sin(double);
KOKKOS_FUNCTION double cos(double);
KOKKOS_FUNCTION double abs(double);
KOKKOS_FUNCTION double pow(double, double);
KOKKOS_FUNCTION bool isfinite(double);
template <class T> KOKKOS_FUNCTION const T &min(const T &a, const T &b) {
  return a < b ? a : b;
}
template <class T> KOKKOS_FUNCTION const T &max(const T &a, const T &b) {
  return a < b ? b : a;
}
template <class T> __device__ void atomic_min(T *, T);
template <class T> __device__ void atomic_max(T *, T);
template <class T> __device__ void atomic_inc(T *);
template <class T> __device__ T atomic_fetch_add(T *, T);

template <class A, class B> struct pair {
  A first;
  B second;
  KOKKOS_FUNCTION pair(A a, B b) : first(a), second(b) {}
};

template <class T, size_t N> struct Array {
  T values[N];
  KOKKOS_FUNCTION static constexpr size_t size() { return N; }
  KOKKOS_FUNCTION constexpr T &operator[](size_t i) { return values[i]; }
  KOKKOS_FUNCTION constexpr const T &operator[](size_t i) const {
    return values[i];
  }
};

template <class T> struct Pointers {
  using value = T;
  static constexpr size_t rank = 0;
};
template <class T> struct Pointers<T *> {
  using value = typename Pointers<T>::value;
  static constexpr size_t rank = 1 + Pointers<T>::rank;
};

template <class Data, class Layout, class Space> class View {
public:
  using value_type = typename Pointers<Data>::value;
  using reference_type = value_type &;
  static constexpr size_t rank = Pointers<Data>::rank;
  static constexpr bool isHost = std::is_same_v<Space, HostSpace>;

  KOKKOS_FUNCTION View() {}
  template <class... Sizes>
    requires(sizeof...(Sizes) == rank)
  explicit View(const std::string &, Sizes...);

  KOKKOS_FUNCTION size_t extent(size_t i) const { return extents[i]; }
  KOKKOS_FUNCTION size_t size() const {
    return rank == 1 ? extents[0] : extents[0] * extents[1];
  }
  KOKKOS_FUNCTION value_type *data() const { return pointer; }

  template <class... Ids>
    requires(isHost && (std::is_integral_v<Ids> && ...))
  __host__ value_type &operator()(Ids... ids) const {
    return pointer[position(ids...)];
  }
  template <class... Ids>
    requires(!isHost && (std::is_integral_v<Ids> && ...))
  __device__ value_type &operator()(Ids... ids) const {
    return pointer[position(ids...)];
  }

  value_type *pointer = nullptr;
  size_t extents[2] = {0, 1};

private:
  KOKKOS_FUNCTION size_t position(size_t i) const { return i; }
  KOKKOS_FUNCTION size_t position(size_t i, size_t j) const {
    return i * extents[1] + j;
  }
};

template <class T, class L, class S>
KOKKOS_FUNCTION View<T *, L, S> subview(const View<T **, L, S> &view, size_t i,
                                        ALL_t) {
  View<T *, L, S> res;
  res.pointer = view.pointer + i * view.extents[1];
  res.extents[0] = view.extents[1];
  return res;
}
template <class T, class L, class S, class A, class B>
KOKKOS_FUNCTION View<T *, L, S> subview(const View<T *, L, S> &view,
                                        const pair<A, B> &range) {
  View<T *, L, S> res;
  res.pointer = view.pointer + range.first;
  res.extents[0] = range.second - range.first;
  return res;
}

// Only the host manages the memory
void fence();
template <class T, class L, class S, class S2>
void deep_copy(const View<T, L, S> &, const View<T, L, S2> &);
template <class T, class L, class S>
void deep_copy(const View<T, L, S> &,
               const typename View<T, L, S>::value_type &);
template <class S, class T, class L, class S2>
View<T, L, S> create_mirror_view_and_copy(S, const View<T, L, S2> &);
template <class S, class T, class L, class S2>
View<T, L, S> create_mirror(S, const View<T, L, S2> &);

template <class T> struct Min {
  using value_type = T;
  explicit Min(T &);
};
template <class T> struct Max {
  using value_type = T;
  explicit Max(T &);
};
template <class T> struct ReducedType {
  using type = T;
};
template <class T>
  requires requires { typename T::value_type; }
struct ReducedType<T> {
  using type = typename T::value_type;
};

template <class F> __global__ void runFor(F f) { f(size_t(0)); }
template <class F, class R> __global__ void runReduce(F f, R *res) {
  f(size_t(0), *res);
}
template <class F, class R> __global__ void runScan(F f, R *res) {
  f(size_t(0), *res, true);
}

template <class F>
void parallel_for(const std::string &, size_t, const F &f) {
  runFor<F><<<1, 1>>>(f);
}
template <class F, class R>
void parallel_reduce(const std::string &, size_t, const F &f, R &&) {
  using Result = typename ReducedType<std::remove_cvref_t<R>>::type;
  runReduce<F, Result><<<1, 1>>>(f, nullptr);
}
template <class F, class R>
void parallel_scan(const std::string &, size_t, const F &f, R &) {
  runScan<F, R><<<1, 1>>>(f, nullptr);
}
} // namespace Kokkos
