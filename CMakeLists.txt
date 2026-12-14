cmake_minimum_required(VERSION 3.10)

project(FlimFVM)

include(CTest)

add_compile_options(-Wall -Wextra -Werror -pedantic -std=c++20)
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  add_compile_options(-g -O0)
endif()

find_program(CCACHE_PROGRAM ccache)
if(CCACHE_PROGRAM)
  set(CMAKE_CXX_COMPILER_LAUNCHER ${CCACHE_PROGRAM})
endif()

find_package(Eigen3 REQUIRED)
find_package(Kokkos REQUIRED CONFIG)

add_subdirectory(src)
add_subdirectory(tests)

add_executable(main main.cpp)
target_link_libraries(main FlimFVM Kokkos::kokkos)

add_custom_target(
  check
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
  DEPENDS unit_tests
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL)
