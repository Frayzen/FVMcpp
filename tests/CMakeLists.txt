find_package(Catch2 REQUIRED)

file(GLOB_RECURSE unit_tests_files ${CMAKE_SOURCE_DIR}/tests/*.cpp)

add_executable(unit_tests ${unit_tests_files})
# VTK is used to read back the exported files
target_link_libraries(unit_tests PRIVATE Catch2::Catch2WithMain FlimFVM
                                         VTK::IOXML)

target_compile_definitions(unit_tests
                           PRIVATE MESHES_DIR="${CMAKE_SOURCE_DIR}/meshes")

include(Catch)

catch_discover_tests(unit_tests)
