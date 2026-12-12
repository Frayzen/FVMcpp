#include "mesh_exporter.hpp"
#include "utils/memory.hpp"

#include <filesystem>
#include <set>
#include <stdexcept>
#include <vector>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

struct MeshExporter::Impl {
  vtkNew<vtkUnstructuredGrid> grid;
  std::set<std::string> names;

  void append(vtkDataSetAttributes *attributes, size_t amountItems,
              const HostView<double **> &values, std::string name);
};

static std::vector<vtkIdType> toVtkIds(const ItemValues<NodeId> &nodes) {
  std::vector<vtkIdType> res;
  for (NodeId node : nodes)
    res.push_back(static_cast<vtkIdType>(node));
  return res;
}

static int polygonType(size_t amountNodes) {
  switch (amountNodes) {
  case 3:
    return VTK_TRIANGLE;
  case 4:
    return VTK_QUAD;
  default:
    return VTK_POLYGON;
  }
}

// In 3D the cells are described by their faces, whatever their shape is
static void insertPolyhedron(vtkUnstructuredGrid &grid, Topology &topology,
                             CellId cell) {
  vtkNew<vtkCellArray> faces;
  std::set<vtkIdType> uniqueNodes;
  for (FaceId face : topology.getCellFaces(cell)) {
    auto nodes = toVtkIds(topology.getUnorderedFaceNodes(face));
    faces->InsertNextCell(static_cast<vtkIdType>(nodes.size()), nodes.data());
    uniqueNodes.insert(nodes.begin(), nodes.end());
  }
  const std::vector<vtkIdType> nodes(uniqueNodes.begin(), uniqueNodes.end());
  grid.InsertNextCell(VTK_POLYHEDRON, static_cast<vtkIdType>(nodes.size()),
                      nodes.data(), faces);
}

MeshExporter::MeshExporter(Mesh &mesh) : impl(std::make_unique<Impl>()) {
  Topology &topology = mesh.topology;
  const size_t dimension = mesh.dimension();

  // VTK points always have 3 coordinates, the missing ones are 0
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  for (NodeId node : topology.nodes()) {
    double coords[3] = {0, 0, 0};
    for (size_t d = 0; d < dimension; d++)
      coords[d] = mesh.geometry[node](d);
    points->InsertNextPoint(coords);
  }
  impl->grid->SetPoints(points);

  impl->grid->AllocateExact(topology.numCells(), topology.numCells());
  for (CellId cell : topology.cells()) {
    if (dimension == 3) {
      insertPolyhedron(*impl->grid, topology, cell);
      continue;
    }
    auto nodes = toVtkIds(topology.getCellNodes(cell));
    impl->grid->InsertNextCell(
        dimension == 1 ? VTK_LINE : polygonType(nodes.size()),
        static_cast<vtkIdType>(nodes.size()), nodes.data());
  }
}

MeshExporter::~MeshExporter() = default;

void MeshExporter::Impl::append(vtkDataSetAttributes *attributes,
                                size_t amountItems,
                                const HostView<double **> &values,
                                std::string name) {
  if (name.empty())
    name = "field" + std::to_string(names.size());
  // CHECK: a field made on another mesh has nothing to do with this one
  if (values.extent(0) != amountItems)
    throw std::invalid_argument("Cannot export \"" + name + "\": it has " +
                                std::to_string(values.extent(0)) +
                                " items but the mesh has " +
                                std::to_string(amountItems));
  // CHECK: VTK silently replaces an array that has the same name
  if (!names.insert(name).second)
    throw std::invalid_argument("Cannot export \"" + name +
                                "\": this name is already used");

  vtkNew<vtkDoubleArray> array;
  array->SetName(name.c_str());
  array->SetNumberOfComponents(static_cast<int>(values.extent(1)));
  array->SetNumberOfTuples(static_cast<vtkIdType>(values.extent(0)));
  for (size_t item = 0; item < values.extent(0); item++)
    for (size_t row = 0; row < values.extent(1); row++)
      array->SetComponent(static_cast<vtkIdType>(item), static_cast<int>(row),
                          values(item, row));
  attributes->AddArray(array);
}

void MeshExporter::appendField(const CellArray<double> &field,
                               const std::string &name) {
  impl->append(impl->grid->GetCellData(), impl->grid->GetNumberOfCells(),
               field.data, name);
}

void MeshExporter::appendField(const NodeArray<double> &field,
                               const std::string &name) {
  impl->append(impl->grid->GetPointData(), impl->grid->GetNumberOfPoints(),
               field.data, name);
}

void MeshExporter::save(const std::string &filename) const {
  // CHECK: ParaView relies on the extension to know how to read the file
  if (std::filesystem::path(filename).extension() != ".vtu")
    throw std::invalid_argument("Cannot export to \"" + filename +
                                "\": the extension must be .vtu");
  vtkNew<vtkXMLUnstructuredGridWriter> writer;
  writer->SetFileName(filename.c_str());
  writer->SetInputData(impl->grid);
  if (writer->Write() != 1)
    throw std::runtime_error("Cannot write \"" + filename + "\"");
}
