#pragma once

#include "equation/ast/ast_values.hpp"
#include "equation/ast/item_ref.hpp"
#include "equation/check.hpp"
#include <cstdint>

class ASTVolume : public ASTAtomic {
public:
  const IndexRef index;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTVolume (index: " << index << ")";
  };

  ASTVolume(const IndexRef &index) : index(index) {};

  ASTPtr copy() const override { return std::make_shared<ASTVolume>(index); }

  RPN makeRPN() const override {
    return RPNNode(RPNTypeMeshVolume, RPNData{.indexSlot = index.value});
  }
};

// CHECK (compile time): only a typed reference (CellRef, FaceRef, NodeRef) has
// a volume
template <ItemId item> ASTPtr volume(const ItemRefT<item> &i) {
  return std::make_shared<ASTVolume>(i);
};

/*
 * One component (x, y or z) of the outward normal of a cell, taken on one of
 * its faces or nodes. It is not a unit vector:
 * - on a face, its length is the surface of the face
 * - on a node, it is half of the sum of the normals of the 2 faces of the cell
 *   attached to the node (see Mesh::nodeNormal)
 */
class ASTNormal : public ASTAtomic {
public:
  const IndexRef cell;
  const IndexRef other;
  const uint8_t component;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTNormal (cell: " << cell << " | other: " << other
              << " | component: " << (size_t)component << ")";
  };

  ASTNormal(const IndexRef &cell, const IndexRef &other, uint8_t component)
      : cell(cell), other(other), component(component) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTNormal>(cell, other, component);
  }

  RPN makeRPN() const override {
    RPNDataNormal data{
        .cellSlot = cell.value,
        .otherSlot = other.value,
        .component = component,
    };
    return RPNNode(RPNTypeMeshNormal, RPNData{.dataNormal = data});
  }
};

// CHECK (compile time): the normal of a cell is only defined on a face or a
// node
template <ItemId item>
concept NormalItem = item == ItemId::face || item == ItemId::node;

template <ItemId item>
  requires NormalItem<item>
ASTAtomicPtr normal(const CellRef &cell, const ItemRefT<item> &other,
                    size_t component) {
  // CHECK: there is no y component in 1D, nor z in 2D
  checkEquation(component < cell.dimension(),
                "component " + std::to_string(component) +
                    " of a normal does not exist in dimension " +
                    std::to_string(cell.dimension()));
  return std::make_shared<ASTNormal>(cell, other, component);
}

// The whole normal, as a (dimension x 1) vector
template <ItemId item>
  requires NormalItem<item>
auto normal(const CellRef &cell, const ItemRefT<item> &other) {
  auto res = std::make_shared<ASTMatrix>(1, cell.dimension());
  for (size_t d = 0; d < cell.dimension(); d++)
    res->getChildren().push_back(normal(cell, other, d));
  return res;
}

/*
 * Distance between the cells on each side of a face, or between the cell and
 * the face on the boundary (see Mesh::distanceAcross)
 */
class ASTDistance : public ASTAtomic {
public:
  const IndexRef cell;
  const IndexRef face;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTDistance (cell: " << cell << " | face: " << face << ")";
  };

  ASTDistance(const IndexRef &cell, const IndexRef &face)
      : cell(cell), face(face) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTDistance>(cell, face);
  }

  RPN makeRPN() const override {
    RPNDataDistance data{.cellSlot = cell.value, .faceSlot = face.value};
    return RPNNode(RPNTypeMeshDistance, RPNData{.dataDistance = data});
  }
};

inline ASTAtomicPtr distanceAcross(const CellRef &cell, const FaceRef &face) {
  return std::make_shared<ASTDistance>(cell, face);
}

/*
 * One coordinate of an item: the one of its barycenter for a cell or a face.
 */
class ASTPosition : public ASTAtomic {
public:
  const IndexRef index;
  const uint8_t component;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTPosition (index: " << index
              << " | component: " << (size_t)component << ")";
  };

  ASTPosition(const IndexRef &index, uint8_t component)
      : index(index), component(component) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTPosition>(index, component);
  }

  RPN makeRPN() const override {
    RPNDataPosition data{.indexSlot = index.value, .component = component};
    return RPNNode(RPNTypeMeshPosition, RPNData{.dataPosition = data});
  }
};

template <ItemId item>
ASTAtomicPtr position(const ItemRefT<item> &index, size_t component) {
  // CHECK: there is no y coordinate in 1D, nor z in 2D
  checkEquation(component < index.dimension(),
                "coordinate " + std::to_string(component) +
                    " does not exist in dimension " +
                    std::to_string(index.dimension()));
  return std::make_shared<ASTPosition>(index, component);
}
