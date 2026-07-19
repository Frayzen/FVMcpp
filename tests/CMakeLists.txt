find_package(Catch2 REQUIRED)

file(GLOB_RECURSE unit_tests_files ${CMAKE_SOURCE_DIR}/tests/*.cpp)

add_executable(unit_tests ${unit_tests_files})
target_include_directories(unit_tests PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(unit_tests PRIVATE Catch2::Catch2WithMain FlimFVM)

include(Catch)

catch_discover_tests(unit_tests)
