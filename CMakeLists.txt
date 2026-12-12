cmake_minimum_required(VERSION 3.10)

project(FlimFVM)

include(CTest)

# The parallel kernels. The place where they run (OpenMP, GPU...) is chosen when
# Kokkos itself is built.
find_package(Kokkos REQUIRED)

add_compile_options(-Wall -Wextra -std=c++20)
if(NOT Kokkos_ENABLE_CUDA)
  # nvcc generates code that has warnings
  add_compile_options(-Werror -pedantic)
endif()

option(FVM_SEPARATE_MEMORY
       "Copy the data sent to the kernels even without GPU, to find missing copies"
       OFF)
if(FVM_SEPARATE_MEMORY)
  add_compile_definitions(FVM_SEPARATE_MEMORY)
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  add_compile_options(-g -O0)
endif()

find_program(CCACHE_PROGRAM ccache)
if(CCACHE_PROGRAM)
  set(CMAKE_CXX_COMPILER_LAUNCHER ${CCACHE_PROGRAM})
endif()

# Looked for here and not in the folder that uses them: a static library needs its
# private dependencies to be visible wherever it is linked
find_package(Eigen3 REQUIRED)
# VTK refers to FastFloat but does not find it when the installed version is newer
# than the one it was built with (as on Arch Linux). It is only needed to compile
# VTK itself, so any version will do.
find_package(FastFloat QUIET)
find_package(VTK 9 REQUIRED COMPONENTS CommonCore CommonDataModel IOXML)

add_subdirectory(src)
add_subdirectory(tests)

add_executable(main main.cpp)
target_link_libraries(main FlimFVM)

add_executable(wind_tunnel wind_tunnel.cpp)
target_link_libraries(wind_tunnel FVMeuler FVMimport FVMexport)

# check_quick and check_deep run one suite, check runs both
foreach(suite quick deep)
  add_custom_target(
    check_${suite}
    COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -L ${suite}
    DEPENDS ${suite}_tests
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    USES_TERMINAL)
endforeach()

add_custom_target(
  check
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
  DEPENDS quick_tests deep_tests
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL)
