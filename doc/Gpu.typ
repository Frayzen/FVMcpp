= Parallel and GPU

The heavy computations are _kernels_: functions given to Kokkos, that runs them for many cells at the same time, on the cores of the processor or on a GPU. The same code is used for both.

#table(
  columns: 2,
  [*In kernels*], [*Only on the host (CPU)*],
  [connectivity, volumes, centers and normals of a mesh], [creation of the nodes and cells of a mesh],
  [evaluation of the fields, assembly of the system], [transformation of the equation into instructions],
  [everything in the Euler solver, `solveBiCGStab`], [`solve`, which uses Eigen],
  [], [reading and writing of files],
)

== Using a GPU

Kokkos must be built for the GPU, then this project with the same compiler. For NVIDIA:

```sh
cmake -B build-gpu -DCMAKE_BUILD_TYPE=Release \
  -DKokkos_ROOT=<Kokkos built with CUDA> -DCMAKE_CXX_COMPILER=<Kokkos>/bin/nvcc_wrapper
```

*This has never been run on a GPU.* It was tested with OpenMP, and the kernels were compiled for an NVIDIA GPU by the checks below.

== Two memories

The processor (_host_) and the GPU (_device_) cannot read the memory of each other. The type of an array says where it is:

#table(
  columns: 3,
  [*Type*], [*Read by*], [*Used for*],
  [`HostView`], [normal code], [`Mesh`, the fields, `LinearSystemMatrix`],
  [`DeviceView`], [kernels], [`DeviceMesh`, `AssemblerContext`, `EulerData`],
)

`toDevice` and `toHost` go from one to the other. They copy the values, unless the memory is the same: *never write in their result*, since it may or may not change the original.

Copies are slow. `Mesh::onDevice` only does them once. `EulerSolver` keeps everything on the device between the steps, so `states()`, `mach()`... should not be called at each step.

== Writing a kernel

```cpp
const DeviceMesh device = mesh.onDevice(MeshCellVolumes);
DeviceView<double *> doubled("doubled", mesh.topology.numCells());
Kokkos::parallel_for(
    "doubled", mesh.topology.numCells(), KOKKOS_LAMBDA(const size_t cell) {
      doubled(cell) = 2 * device.cellVolumes(cell, 0);
    });
HostView<double *> res = toHost(doubled);
```

- *Request the parts of the mesh that are read*, here `MeshCellVolumes`. The others are empty.
- *An iteration only writes what belongs to its own item.* To add something to both cells of a face, store it on the face, then let each cell read its faces. This is what the Euler solver does with its fluxes.
- *Total over the items*: `Kokkos::parallel_reduce`. Position of each item in a list: `Kokkos::parallel_scan`.
- *Functions called by a kernel* need `KOKKOS_FUNCTION`, and must be in the same file or in a header.
- *Not available*: `std::` functions and containers (use `Kokkos::sqrt`, `Kokkos::Array`...), exceptions (check before the kernel), virtual functions.
- *Not in a private member function*, and without using the members of the class: they are on the host. Copy them in local variables, or write a free function.

== Finding mistakes without a GPU

With OpenMP there is a single memory, so many mistakes still work. Two tools find them:

- *The `gpu.*` tests* compile each file that has kernels for an NVIDIA GPU, with clang and a fake Kokkos (`tests/gpu/Kokkos_Core.hpp`). They reject a kernel that calls a function of the host or reads a `HostView`, and normal code that reads a `DeviceView`. They need clang, but neither GPU nor CUDA. If a kernel uses something new from Kokkos, add it to the fake one.
- *`cmake -DFVM_SEPARATE_MEMORY=ON`* always copies the values in `toDevice` and `toHost`, as with a GPU. A test that fails only with this option relies on a missing copy.

They do not replace a test on a real GPU: they do not run the kernels there, and nvcc has a few more restrictions than clang.

== Reproducibility

The results are identical with any amount of threads, with two exceptions, because the order of a sum over all the cells changes: the residual of the Euler solver, and `solveBiCGStab`, whose solution changes within its tolerance. On a GPU, the last digits will differ, since its `sin`, `pow`... are not exactly the same.
