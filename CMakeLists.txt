cmake_minimum_required(VERSION 3.5)
project(FlimFVM)
file(GLOB_RECURSE sources src/*.cpp)

add_executable(FlimFVM ${sources})
target_include_directories(FlimFVM PUBLIC src)
target_compile_options(FlimFVM PUBLIC -Wall -Wextra -Werror -pedantic
                                      -std=c++20)
