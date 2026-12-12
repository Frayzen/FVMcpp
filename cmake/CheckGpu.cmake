# Compile a file that has kernels as if it was for an NVIDIA GPU, without GPU nor
# CUDA. This finds what OpenMP accepts but not a GPU:
# - a kernel that calls a function of the host (missing KOKKOS_FUNCTION, std::...)
# - a kernel that reads a HostView, or the host that reads a DeviceView
#
# The real Kokkos is replaced by tests/gpu/Kokkos_Core.hpp. The result is not
# linked nor executed, so this does not replace a test on a real GPU.
#
# cmake -DCLANG=<clang++> -DROOT=<project> -DFILE=<.cpp> -P <this file>
foreach(side device host)
  execute_process(
    COMMAND
      ${CLANG} -x cuda --cuda-${side}-only -nocudainc -nocudalib
      # A constexpr function is not available on the device, as with nvcc
      -Xclang -fno-cuda-host-device-constexpr -std=c++20 -O1 -S -o -
      -I${ROOT}/tests/gpu -I${ROOT}/src ${FILE}
    RESULT_VARIABLE result
    OUTPUT_VARIABLE assembly
    ERROR_VARIABLE errors)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${FILE} (${side}):\n${errors}")
  endif()
  # Otherwise nothing was checked
  if(side STREQUAL "device" AND NOT assembly MATCHES "\\.entry")
    message(FATAL_ERROR "${FILE} has no kernel")
  endif()
endforeach()
