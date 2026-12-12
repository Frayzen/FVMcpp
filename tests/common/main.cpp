#include <Kokkos_Core.hpp>
#include <catch2/catch_session.hpp>

// Kokkos has to be started before the tests, so Catch2 cannot provide the main
int main(int argc, char **argv) {
  Kokkos::ScopeGuard kokkos(argc, argv);
  return Catch::Session().run(argc, argv);
}
