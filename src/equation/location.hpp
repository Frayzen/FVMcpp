#pragma once

#include "equation/ast_type.hpp"
#include <stdexcept>
enum Location {
  LOCATION_NODE,
  LOCATION_FACE,
  LOCATION_CELL,
};

Location getLocationFromAstNodeType(AstNodeType type) {
  switch (type) {
  case AST_NODE_TYPE_SUM_CELLS:
    return LOCATION_CELL;
  case AST_NODE_TYPE_SUM_FACES:
    return LOCATION_FACE;
  case AST_NODE_TYPE_SUM_NODES:
    return LOCATION_NODE;
  default:
    throw std::invalid_argument("Invalid AstNodeType for location");
  }
}
