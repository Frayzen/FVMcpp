fvm_add_library(
  euler
  SOURCES
  euler_solver.cpp
  gas.cpp
  wind_tunnel.cpp
  DEPENDS
  mesh)

# Thousands of steps are needed to reach a steady flow: without optimisation it
# takes minutes instead of seconds. The assertions remain in debug.
target_compile_options(FVMeuler PRIVATE -O2)
