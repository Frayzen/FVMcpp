#pragma once
#include "ast.hpp"
#include "ast_values.hpp"
#include "equation/ast/item_ref.hpp"
#include "equation/check.hpp"
#include "equation/rpn/rpn_node.hpp"
#include <cstdint>

class ASTUnknown : public ASTAtomic {
public:
  const IndexRef index;
  const uint16_t unknownRowId;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTUnknown (index: " << index
              << " | unknownId: " << (size_t)unknownRowId << ")";
  }

  ASTUnknown(const IndexRef &index, size_t unknownId)
      : index(index), unknownRowId(unknownId) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTUnknown>(index, unknownRowId);
  }

  RPN makeRPN() const override {
    RPNDataUnknown data{
        .indexSlot = index.value,
        .unknownRow = unknownRowId,
    };
    return RPNNode(RPNTypeUnknown, RPNData{.dataUnknown = data});
  }
};

/*
 * The unknown of a system, with `size` values on each item of the given type.
 *
 * CHECK (compile time): it can only be evaluated on the item type it lives on,
 * for example a CellUnknown on a CellRef.
 */
template <ItemId item> class UnknownT {
private:
  UnknownT(size_t size) : size(size) {
    // CHECK: without any value per item there is nothing to solve, and the row
    // of a value is stored on 16 bits
    checkEquation(size > 0 && size <= UINT16_MAX,
                  "the unknown must have between 1 and 65535 rows, got " +
                      std::to_string(size));
  }
  friend class MeshArithmetic;

public:
  const size_t size;

  auto operator()(const ItemRefT<item> &index) const {
    auto res = std::make_shared<ASTMatrix>(1, size);
    for (size_t i = 0; i < size; i++)
      res->getChildren().push_back(std::make_shared<ASTUnknown>(index, i));
    return res;
  }

  auto operator()(const ItemRefT<item> &index, size_t unknownId) const {
    // CHECK: a row out of range would be read as the unknown of the next item
    checkEquation(unknownId < size, "row " + std::to_string(unknownId) +
                                        " requested on an unknown of " +
                                        std::to_string(size) + " row(s)");
    return std::make_shared<ASTUnknown>(index, unknownId);
  }
};

using NodeUnknown = UnknownT<ItemId::node>;
using FaceUnknown = UnknownT<ItemId::face>;
using CellUnknown = UnknownT<ItemId::cell>;
