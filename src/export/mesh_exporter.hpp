#pragma once

#include "mesh/mesh.hpp"
#include "mesh/mesh_items/per_item_array.hpp"
#include <memory>
#include <string>

/*
 * Save a mesh and the values that are on it as a VTK file, that can be opened
 * with ParaView:
 *
 *   MeshExporter exporter(mesh);
 *   exporter.appendField(temperature, "temperature");
 *   exporter.save("result.vtu");
 *
 * The mesh and the fields are copied when they are given: changing them
 * afterwards has no effect on the file.
 */
class MeshExporter {
public:
  MeshExporter(Mesh &mesh);
  ~MeshExporter();

  /*
   * Add values that are on the cells or on the nodes of the mesh, such as a
   * CellField or a NodeField. Each row of the field is a component of the saved
   * array. Without name, it is called field0, field1, ... in order of addition.
   *
   * Throws std::invalid_argument if the field does not have the size of the
   * mesh or if the name is already used.
   *
   * CHECK (compile time): the format has no place for values on the faces, so a
   * FaceField or a BoundFaceField is not accepted.
   */
  void appendField(const CellArray<double> &field,
                   const std::string &name = "");
  void appendField(const NodeArray<double> &field,
                   const std::string &name = "");

  // Throws std::invalid_argument if the extension is not .vtu, and
  // std::runtime_error if the file cannot be written
  void save(const std::string &filename) const;

private:
  // Keeps VTK out of this header, so that only this library depends on it
  struct Impl;
  std::unique_ptr<Impl> impl;
};
