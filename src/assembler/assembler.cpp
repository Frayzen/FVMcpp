#include "assembler.hpp"
#include "equation/rpn/rpn_node.hpp"
#include "equation/rpn/rpn_stats.hpp"
#include "mesh/mesh_items/item_id.hpp"

using IdType = NodeId::base_type;

struct AssemblerIterator {
  IdType cur;
  IdType *list;
  uint8_t amount;
};

constexpr int combine(Location a, Location b) {
  return (static_cast<int>(a) << 8) | static_cast<int>(b);
}

static void handleBuild(Topology &topo, Location from, Location to) {
  assert(from != to);
  switch (combine(from, to)) {
  case combine(LocationCell, LocationFace):
    // std::cout << "Building CELL to FACE" << std::endl;
    topo.getCellFaces(0);
    break;
  case combine(LocationCell, LocationNode):
    // std::cout << "Building CELL to NODE" << std::endl;
    topo.getCellNodes(0);
    break;
  case combine(LocationFace, LocationNode):
    // std::cout << "Building FACE to NODE" << std::endl;
    topo.getUnorderedFaceNodes(0);
    break;

  default:
    std::cerr << "Values " << from << " and " << to
              << " are not yet implemented ";
    throw std::runtime_error(" Unhandled values ");
    break;
  }
}

void Assembler::buildRequiredConnectivity(Mesh &m, size_t maxIndices) {
  auto &topo = m.topology;
  std::vector<Location> indices(maxIndices);
  indices[0] = rootLocation;
  for (auto rpn : rpns) {
    std::map<size_t, size_t> oldToNewId;
    for (auto node : rpn.nodes) {
      if (node.type == RPNTypeSumBegin) {
        RPNDataSumBegin data = node.data.dataSumBegin;
        indices[data.createIndex] = data.location;
        handleBuild(topo, indices[data.sourceIndexRef], data.location);
      }
    }
  }
}

void Assembler::assemble(Mesh &m) {
  RPNStats stats = RPNStats::init();
  for (RPN rpn : rpns) {
    RPNStats cur = computeRPNStats(rpn);
    stats.merge(cur);
  }
  buildRequiredConnectivity(m, stats.maxSimultaneousIndices);

  // std::cout << stats << std::endl;
}
