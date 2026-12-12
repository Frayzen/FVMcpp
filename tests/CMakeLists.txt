find_package(Catch2 REQUIRED)
include(Catch)

#[[
There are two suites, with the files of the folder of the same name:
- quick_tests: a few milliseconds per test, to run after each change
- deep_tests: large meshes, convergence, long simulations

`ctest -L quick` and `ctest -L deep` only run one of them.
]]
function(add_test_suite suite)
  file(GLOB_RECURSE files CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/tests/${suite}/*.cpp
       ${CMAKE_SOURCE_DIR}/tests/common/*.cpp)
  add_executable(${suite}_tests ${files})
  target_include_directories(${suite}_tests PRIVATE ${CMAKE_SOURCE_DIR}/tests/common)
  # VTK is used to read back the exported files
  target_link_libraries(${suite}_tests PRIVATE Catch2::Catch2 FlimFVM VTK::IOXML)
  target_compile_definitions(${suite}_tests
                             PRIVATE MESHES_DIR="${CMAKE_SOURCE_DIR}/meshes")
  # The tests run in parallel: they would slow each other down by using every
  # core. No list is possible in the properties, it would be split.
  catch_discover_tests(
    ${suite}_tests
    PROPERTIES ENVIRONMENT OMP_NUM_THREADS=2
               PROCESSORS 2
               LABELS ${suite}
               ${ARGN})
endfunction()

# A test that becomes slow must move to the other suite
add_test_suite(quick TIMEOUT 10)
add_test_suite(deep)

# Check that the kernels can be compiled for a GPU, if clang is installed
find_program(CLANG_PROGRAM clang++)
if(CLANG_PROGRAM)
  execute_process(COMMAND ${CLANG_PROGRAM} --print-targets
                  OUTPUT_VARIABLE clang_targets ERROR_QUIET)
endif()
if(clang_targets MATCHES "nvptx64")
  file(GLOB_RECURSE sources RELATIVE ${CMAKE_SOURCE_DIR}/src
       CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)
  foreach(source ${sources})
    file(STRINGS ${CMAKE_SOURCE_DIR}/src/${source} kernels REGEX KOKKOS_LAMBDA)
    if(kernels)
      add_test(
        NAME gpu.${source}
        COMMAND
          ${CMAKE_COMMAND} -DCLANG=${CLANG_PROGRAM} -DROOT=${CMAKE_SOURCE_DIR}
          -DFILE=${CMAKE_SOURCE_DIR}/src/${source} -P
          ${CMAKE_SOURCE_DIR}/cmake/CheckGpu.cmake)
      set_tests_properties(gpu.${source} PROPERTIES LABELS deep)
    endif()
  endforeach()
else()
  message(STATUS "The GPU checks are disabled: they need clang++ with nvptx64")
endif()
