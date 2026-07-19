#include "equation.hpp"

std::ostream &operator<<(std::ostream &os, Equation eq) {
  os << "Coeffs: [";
  for (int n = 0; n < eq.size() - 2; ++n) {
    os << "neighbour " << n << ":" << eq.neighbor(n) << ", ";
  }
  os << "self:" << eq.self() << ", const:" << eq.constant() << "]\n";

  return os;
}
