#pragma once
#include "item_id.hpp"
#include "mesh/mesh_items/per_item_array.hpp"

template <ItemId itemType, typename DataType>
class PerItemValue : public PerItemArray<itemType, DataType> {
public:
  PerItemValue(size_t size) : PerItemArray<itemType, DataType>(size, 1) {};

  // One value per item: the view has a single column
  PerItemValue(HostView<DataType **> view)
      : PerItemArray<itemType, DataType>(view) {
    assert(view.extent(1) == 1);
  }

  DataType &operator[](ItemIdT<itemType> i) {
    return this->data(static_cast<size_t>(i), 0);
  }

  auto begin() const { return this->data.data(); }
  auto end() const { return this->data.data() + this->data.size(); }

  const DataType &operator[](ItemIdT<itemType> i) const {
    assert(i < this->data.size());
    return this->data(static_cast<size_t>(i), 0);
  }
};

template <typename DataType>
using CellValue = PerItemValue<ItemId::cell, DataType>;

template <typename DataType>
using FaceValue = PerItemValue<ItemId::face, DataType>;

template <typename DataType>
using NodeValue = PerItemValue<ItemId::node, DataType>;

template <typename DataType>
using BoundFaceValue = PerItemValue<ItemId::boundary_face, DataType>;
