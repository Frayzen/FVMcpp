fvm_add_library(
  solver
  SOURCES
  bicgstab.cpp
  csr_matrix.cpp
  solver.cpp
  DEPENDS
  utils
  matrix
  PRIVATE_LIBRARIES
  Eigen3::Eigen)

# As for the Euler solver: much slower without optimisation, even in debug
target_compile_options(FVMsolver PRIVATE -O2)
