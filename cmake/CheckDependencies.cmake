# Check that a folder of src/ only includes itself and its declared dependencies,
# and that every declared dependency is used.
#
# cmake -DSOURCE_DIR=<src> -DFOLDER=<name> -DDEPENDS=<a,b> -P <this file>
string(REPLACE "," ";" DEPENDS "${DEPENDS}")
file(GLOB_RECURSE files ${SOURCE_DIR}/${FOLDER}/*.hpp
     ${SOURCE_DIR}/${FOLDER}/*.cpp)

set(used "")
foreach(file ${files})
  file(STRINGS ${file} includes REGEX "^#include \"[^/\"]+/")
  foreach(include ${includes})
    string(REGEX REPLACE "^#include \"([^/\"]+)/.*" "\\1" included "${include}")
    if(included STREQUAL FOLDER OR NOT IS_DIRECTORY ${SOURCE_DIR}/${included})
      continue()
    endif()
    list(APPEND used ${included})
    if(NOT included IN_LIST DEPENDS)
      message(SEND_ERROR "${file}: ${include}\n"
                         "${included} is not in the DEPENDS of ${FOLDER}")
    endif()
  endforeach()
endforeach()

foreach(dependency ${DEPENDS})
  if(NOT dependency IN_LIST used)
    message(SEND_ERROR "${FOLDER} does not use its dependency ${dependency}")
  endif()
endforeach()
