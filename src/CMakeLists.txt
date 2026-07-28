cmake_minimum_required(VERSION 3.10)
project(FVM)

# Initialize list to collect all library targets
set(FVMLibraries "")

add_library(MyPrecompiledHeaders STATIC dummy.cpp)
target_precompile_headers(MyPrecompiledHeaders PUBLIC
                          ${CMAKE_CURRENT_SOURCE_DIR}/pch.hpp)
target_link_libraries(MyPrecompiledHeaders PUBLIC Eigen3::Eigen)

# Get all directories in the current folder
file(
  GLOB children
  RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/*)
set(SUBDIRS "")
foreach(child ${children})
  if(IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/${child})
    list(APPEND SUBDIRS ${child})
  endif()
endforeach()

# Iterate over each subdirectory
foreach(SUBDIR ${SUBDIRS})
  # Look for .cpp files in this subdirectory
  file(GLOB_RECURSE SOURCE_FILES ${CMAKE_CURRENT_SOURCE_DIR}/${SUBDIR}/*.cpp)

  message(DEBUG "SOURCES: ${SOURCE_FILES}")

  # If there are source files, create a library
  if(SOURCE_FILES)
    # Create library name: FVM + folder name (capitalized) e.g., "matrix" ->
    # "FVMmatrix"
    string(REPLACE " " "_" LIB_NAME "FVM${SUBDIR}")

    # Create the library
    add_library(${LIB_NAME} ${SOURCE_FILES})
    target_precompile_headers(${LIB_NAME} REUSE_FROM MyPrecompiledHeaders)

    # Add to the list of FVM libraries
    list(APPEND FVMLibraries ${LIB_NAME})

    # Optional: Set properties for the library
    target_include_directories(${LIB_NAME} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(${LIB_NAME} PUBLIC Eigen3::Eigen)

    message(DEBUG "Created library: ${LIB_NAME} from ${SUBDIR}")
  else()
    message(DEBUG "No .cpp files found in ${SUBDIR}, skipping")
  endif()
endforeach()

# Export the list of libraries to parent scope (if this is a subdirectory)
set(FVMLibraries
    ${FVMLibraries}
    PARENT_SCOPE)

add_library(FlimFVM INTERFACE)
target_link_libraries(FlimFVM INTERFACE ${FVMLibraries})

# Print summary
message(DEBUG "Found FVM libraries: ${FVMLibraries}")
