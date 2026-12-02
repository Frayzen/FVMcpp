#pragma once

#include "mesh/mesh_items/item_id.hpp"
#include <cstdint>

/*
 * An Index, in the context of RPN notation represents a math variable attached
 * to a mesh element. For example, the index represent the j letter that stands
 * for a given cell in the equations.
 */

using IndexRef = uint8_t;
using IndexValue = ItemIdBaseType;
