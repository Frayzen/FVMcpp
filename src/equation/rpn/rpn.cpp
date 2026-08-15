#include "rpn.hpp"

void RPN::append(const RPN &other) {
  for (auto c : other.nodes)
    nodes.push_back(c);
}
