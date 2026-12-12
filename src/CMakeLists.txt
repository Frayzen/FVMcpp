# Each folder is a library named FVM<folder>, described by its own CMakeLists.txt
#
#   fvm_add_library(<folder>
#     SOURCES <files>...
#     DEPENDS <folders>...         # other folders of src/ that are included
#     PRIVATE_LIBRARIES <libs>...) # external libraries, hidden from the users
#
# A folder without sources (headers only) cannot be a static library, it is an
# INTERFACE one.
#
# All the folders share the same include directory (src/), so the compiler does
# not notice an include that is missing from DEPENDS. A test does it instead.
function(fvm_add_library folder)
  cmake_parse_arguments(ARG "" "" "SOURCES;DEPENDS;PRIVATE_LIBRARIES" ${ARGN})
  set(target FVM${folder})

  if(ARG_SOURCES)
    add_library(${target} STATIC ${ARG_SOURCES})
    set(visibility PUBLIC)
    target_link_libraries(${target} PRIVATE ${ARG_PRIVATE_LIBRARIES})
  else()
    add_library(${target} INTERFACE)
    set(visibility INTERFACE)
  endif()

  target_include_directories(${target} ${visibility} ${FVM_SOURCE_DIR})
  foreach(dependency ${ARG_DEPENDS})
    target_link_libraries(${target} ${visibility} FVM${dependency})
  endforeach()

  string(REPLACE ";" "," depends "${ARG_DEPENDS}")
  add_test(
    NAME dependencies.${folder}
    COMMAND
      ${CMAKE_COMMAND} -DSOURCE_DIR=${FVM_SOURCE_DIR} -DFOLDER=${folder}
      -DDEPENDS=${depends} -P ${PROJECT_SOURCE_DIR}/cmake/CheckDependencies.cmake)
  set_tests_properties(dependencies.${folder} PROPERTIES LABELS quick)
endfunction()

set(FVM_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR})

# A folder can only depend on the ones that are above it
set(FVM_FOLDERS
    utils
    mesh
    matrix
    solver
    equation
    assembler
    euler
    io
    import
    export)

# Everything at once
add_library(FlimFVM INTERFACE)
foreach(folder ${FVM_FOLDERS})
  add_subdirectory(${folder})
  target_link_libraries(FlimFVM INTERFACE FVM${folder})
endforeach()
