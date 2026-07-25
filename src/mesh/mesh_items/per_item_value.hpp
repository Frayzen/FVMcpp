#pragma once
#include "item_id.hpp"
#include "mesh/mesh_items/per_item_array.hpp"

template <ItemType itemType, typename DataType>
class PerItemValue : public PerItemArray<itemType, DataType> {
public:
  PerItemValue(size_t size) : PerItemArray<itemType, DataType>(size, 1) {};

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
using CellValue = PerItemValue<ItemType::cell, DataType>;

template <typename DataType>
using FaceValue = PerItemValue<ItemType::face, DataType>;

template <typename DataType>
using NodeValue = PerItemValue<ItemType::node, DataType>;

template <typename DataType>
using BoundFaceValue = PerItemValue<ItemType::boundary_face, DataType>;
