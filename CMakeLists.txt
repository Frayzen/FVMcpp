cmake_minimum_required(VERSION 3.10)

project(FlimFVM)
file(GLOB_RECURSE sources ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)

file(GLOB_RECURSE tests ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)

# find_package(Kokkos REQUIRED)

add_library(FlimFVM ${sources})
target_include_directories(FlimFVM PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_options(FlimFVM PUBLIC -Wall -Wextra -Werror -pedantic
                                      -std=c++20)

add_executable(main main.cpp)
target_link_libraries(main FlimFVM)

find_package(Catch2 REQUIRED)

add_executable(tests ${tests})
target_include_directories(tests PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(tests PRIVATE Catch2::Catch2WithMain FlimFVM)

include(CTest)
include(Catch)

catch_discover_tests(tests DISCOVERY_MODE POST_BUILD)

add_custom_target(
  check
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
  DEPENDS tests
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL)
