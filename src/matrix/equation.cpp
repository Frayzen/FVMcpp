#include "equation.hpp"

std::ostream &operator<<(std::ostream &os, Equation eq) {
  os << "Coeffs: [";
  if (eq.size() > 1) {
    for (size_t n = 0; n < eq.size() - 2; ++n)
      os << "neighbour " << n << ":" << eq.neighbor(n) << ", ";
  }
  if (eq.size() > 0)
    os << "self:" << eq.self() << ",";
  os << "const:" << eq.constant() << "]\n";
  return os;
}
