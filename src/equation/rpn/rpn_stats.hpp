#pragma once

#include "equation/rpn/rpn.hpp"
#include <cstddef>
struct RPNStats {
  size_t maxSimultaneousIndices;
  size_t maxDepth;
  void merge(const RPNStats &other) {
    maxSimultaneousIndices =
        std::max(other.maxSimultaneousIndices, maxSimultaneousIndices);
    maxDepth = std::max(other.maxDepth, maxDepth);
  };

  inline static RPNStats init() {
    return RPNStats{.maxSimultaneousIndices = 1, .maxDepth = 0};
  }
};

inline std::ostream &operator<<(std::ostream &os, const RPNStats &stats) {
  os << " ──── STATISTICS ──── \n";
  os << " * MAX SIMULTANEOUS INDICES : " << stats.maxSimultaneousIndices
     << "\n";
  os << " * MAX DEPTH : " << stats.maxDepth << "\n";
  os << " ──────────────────── \n";
  return os;
}

RPNStats computeRPNStats(RPN &rpn);
