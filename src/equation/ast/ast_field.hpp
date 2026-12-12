#pragma once

#include "equation/ast/ast_values.hpp"
#include "equation/ast/item_ref.hpp"
#include "equation/check.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include <cstdint>

// The value of one row of a field, see FieldT
class ASTField : public ASTAtomic {
public:
  const RPNField field;
  const IndexRef index;
  const uint32_t row;

  std::ostream &print(std::ostream &os) const override {
    return os << "ASTField (index: " << index << " | row: " << row << ")";
  };

  ASTField(const RPNField &field, const IndexRef &index, uint32_t row)
      : field(field), index(index), row(row) {};

  ASTPtr copy() const override {
    return std::make_shared<ASTField>(field, index, row);
  }

  RPN makeRPN() const override {
    RPNDataField data{.indexSlot = index.value, .fieldId = 0, .row = row};
    RPN res = RPNNode(RPNTypeField, RPNData{.dataField = data});
    res.fields.push_back(field);
    return res;
  }
};

/*
 * Known values on every item of a given type of a mesh, with `getItemSize()`
 * rows per item. It is usually made from an equation without unknown, see
 * makeField.
 *
 * With the id of an item (e.g. a CellId) it gives the actual value. With a
 * reference (e.g. a CellRef) it can be used in an equation, as a scalar if
 * there is a single row and as a vector otherwise.
 *
 * Like the views, copies share the same values.
 */
template <ItemId item> class FieldT : public PerItemArray<item, double> {
public:
  FieldT(size_t amountItems, size_t rows)
      : PerItemArray<item, double>(amountItems, rows) {}

  // From the values of every row of the first item, then of the second one, ...
  // This is how the result of a system is ordered:
  //   CellField solution(solve(matrix), unknownSize);
  FieldT(const Kokkos::View<double *> &values, size_t rows)
      : FieldT(rows == 0 ? 0 : values.size() / rows, rows) {
    // CHECK: every item has the same amount of rows
    checkEquation(rows != 0 && values.size() % rows == 0,
                  std::to_string(values.size()) +
                      " values cannot be split in items of " +
                      std::to_string(rows) + " row(s)");
    for (size_t i = 0; i < values.size(); i++)
      this->data(i / rows, i % rows) = values(i);
  }

  using PerItemArray<item, double>::operator();

  // CHECK (compile time): a field can only be evaluated on the item type it is
  // defined on, for example a CellField on a CellRef
  ASTPtr operator()(const ItemRefT<item> &index) const {
    if (this->getItemSize() == 1)
      return (*this)(index, 0);
    auto res = std::make_shared<ASTMatrix>(1, this->getItemSize());
    for (size_t row = 0; row < this->getItemSize(); row++)
      res->getChildren().push_back((*this)(index, row));
    return res;
  }

  ASTAtomicPtr operator()(const ItemRefT<item> &index, size_t row) const {
    // CHECK: a row out of range would be read as a value of the next item
    checkEquation(row < this->getItemSize(),
                  "row " + std::to_string(row) + " requested on a field of " +
                      std::to_string(this->getItemSize()) + " row(s)");
    return std::make_shared<ASTField>(
        RPNField{.values = this->data, .location = locationOf<item>()}, index,
        row);
  }
};

using NodeField = FieldT<ItemId::node>;
using FaceField = FieldT<ItemId::face>;
using CellField = FieldT<ItemId::cell>;
using BoundFaceField = FieldT<ItemId::boundary_face>;
