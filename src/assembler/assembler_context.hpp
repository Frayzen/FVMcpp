#pragma once

#include "equation/index.hpp"
#include "equation/rpn/rpn.hpp"
#include "mesh/device_mesh.hpp"
#include "utils/memory.hpp"

struct AssemblerIterator {
  Location location;
  const IndexValue *list; // in the memory of the device
  uint32_t currentValuePosition;
  uint32_t amountValues;
  IndexValue currentValue;
};

// Where the values of a field are in `AssemblerContext::fieldValues`
struct FieldRange {
  size_t offset;
  size_t rows;
};

/*
 * Everything that is needed to run the instructions on an item. The kernels
 * capture it by copy, so it only contains views of the device and plain values.
 */
struct AssemblerContext {
  DeviceMesh mesh;
  size_t amountRootNodeItems;
  Location rootLocation;
  size_t unknownSize;
  DeviceView<RPNNode *> rpnNodes;
  // All the fields one after the other: a view cannot contain other views
  DeviceView<double *> fieldValues;
  DeviceView<FieldRange *> fieldRanges;
  // One row per root item, so that they can run at the same time
  DeviceView<AssemblerIterator **> iterators;
  DeviceView<double **> stacks;
};
