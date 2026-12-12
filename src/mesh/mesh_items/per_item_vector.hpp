#pragma once
#include "mesh/mesh_items/item_id.hpp"
#include "mesh/mesh_items/item_values.hpp"
#include "utils/memory.hpp"
#include <vector>

template <ItemId itemType, typename DataType> class PerItemVector {
public:
  PerItemVector() = default;
  PerItemVector(std::vector<size_t> offsets_vec,
                std::vector<std::remove_const_t<DataType>> data_vec)
      : offsets("offsets", offsets_vec.size()), data("data", data_vec.size()) {
    for (size_t i = 0; i < offsets_vec.size(); i++)
      offsets(i) = offsets_vec[i];
    for (size_t i = 0; i < data_vec.size(); i++)
      data(i) = data_vec[i];
  };

  PerItemVector(HostView<size_t *> offsets,
                HostView<std::remove_const_t<DataType> *> data)
      : offsets(offsets), data(data) {}

  HostView<size_t *> offsets;
  HostView<std::remove_const_t<DataType> *> data;

  size_t size() const { return offsets.size() == 0 ? 0 : offsets.size() - 1; }

  ItemValues<DataType> operator[](ItemIdT<itemType> row_idx) {
    size_t offset_id = row_idx;
    auto from = offsets(offset_id);
    auto to = offsets(offset_id + 1);
    auto sub = Kokkos::subview(data, Kokkos::pair(from, to));
    return ItemValues<DataType>(sub);
  }

  const ItemValues<DataType> operator[](ItemIdT<itemType> row_idx) const {
    size_t offset_id = row_idx;
    auto from = offsets(offset_id);
    auto to = offsets(offset_id + 1);
    auto sub = Kokkos::subview(data, Kokkos::pair(from, to));
    return ItemValues<DataType>(sub);
  }
};

template <typename DataType>
using CellVector = PerItemVector<ItemId::cell, DataType>;

template <typename DataType>
using FaceVector = PerItemVector<ItemId::face, DataType>;

template <typename DataType>
using NodeVector = PerItemVector<ItemId::node, DataType>;
