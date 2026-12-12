#pragma once

#include "mesh/mesh_items/item_id.hpp"
#include <cstdint>

/*
 * An Index, in the context of RPN notation represents a math variable attached
 * to a mesh element. For example, the index represent the j letter that stands
 * for a given cell in the equations.
 *
 * The IndexSlot identifies the variable itself (see IndexRef for its typed
 * version in the AST), the IndexValue is the mesh item it currently stands for.
 */

using IndexSlot = uint32_t;
using IndexValue = ItemIdBaseType;
