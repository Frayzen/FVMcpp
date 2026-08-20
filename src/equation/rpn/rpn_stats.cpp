#include "rpn_stats.hpp"

RPNStats computeTreeNodeStat(RPNTreeNode &cur) {
  RPNStats stats = RPNStats::init();
  for (auto c : cur.children) {
    auto cStats = computeTreeNodeStat(*c);
    stats.merge(cStats);
  }
  stats.maxDepth++;
  switch (cur.node->type) {
  case RPNTypeSumEnd:
    stats.maxSimultaneousIndices++;
    break;
  default:
    break;
  }
  return stats;
}

RPNStats computeRPNStats(RPN &rpn) {
  RPNStats stats = RPNStats::init();
  for (std::shared_ptr<RPNTreeNode> tree : rpn.buildTrees())
    stats.merge(computeTreeNodeStat(*tree));
  return stats;
}
