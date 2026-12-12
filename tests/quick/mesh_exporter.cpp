#include "export/mesh_exporter.hpp"
#include "export/time_series_exporter.hpp"
#include "solver/solver.hpp"
#include "utils.hpp"
#include <catch2/generators/catch_generators.hpp>
#include <concepts>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

#include <vtkCell.h>
#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

// Only values on the cells and the nodes have a place in the file
template <typename Field>
concept CanExport =
    requires(MeshExporter exporter, Field f) { exporter.appendField(f); };
static_assert(CanExport<CellField>);
static_assert(CanExport<NodeField>);
static_assert(CanExport<CellValue<double>>);
static_assert(!CanExport<FaceField>);
static_assert(!CanExport<BoundFaceField>);

// Save the file, read it back, and delete it
static vtkNew<vtkUnstructuredGrid> saveAndRead(const MeshExporter &exporter) {
  // The tests may run in parallel, each one in its own process
  const auto path = std::filesystem::temp_directory_path() /
                    ("flimfvm_" + std::to_string(getpid()) + ".vtu");
  exporter.save(path.string());
  vtkNew<vtkXMLUnstructuredGridReader> reader;
  reader->SetFileName(path.c_str());
  reader->Update();
  vtkNew<vtkUnstructuredGrid> res;
  res->DeepCopy(reader->GetOutput());
  std::filesystem::remove(path);
  return res;
}

static void checkArray(vtkDataArray *array,
                       const std::vector<std::vector<double>> &expected) {
  REQUIRE(array != nullptr);
  REQUIRE(array->GetNumberOfTuples() == static_cast<int>(expected.size()));
  for (size_t i = 0; i < expected.size(); i++) {
    REQUIRE(array->GetNumberOfComponents() ==
            static_cast<int>(expected[i].size()));
    for (size_t row = 0; row < expected[i].size(); row++)
      CHECK(array->GetComponent(i, row) == Catch::Approx(expected[i][row]));
  }
}

TEST_CASE("The exported mesh is the same", "[export]") {
  const int dimension = GENERATE(1, 2, 3);
  INFO("dimension " << dimension);
  const std::vector<double> to = {4, 3, 2};
  const std::vector<size_t> cells = {2, 3, 1};
  Mesh mesh = createCartesianGrid(std::vector<double>(dimension, 0),
                                  {to.begin(), to.begin() + dimension},
                                  {cells.begin(), cells.begin() + dimension});

  auto grid = saveAndRead(MeshExporter(mesh));

  REQUIRE(grid->GetNumberOfPoints() ==
          static_cast<int>(mesh.topology.numNodes()));
  for (NodeId node : mesh.topology.nodes())
    for (int d = 0; d < 3; d++)
      CHECK(grid->GetPoint(node)[d] ==
            (d < dimension ? mesh.geometry[node](d) : 0));

  REQUIRE(grid->GetNumberOfCells() ==
          static_cast<int>(mesh.topology.numCells()));
  const int types[] = {VTK_LINE, VTK_QUAD, VTK_POLYHEDRON};
  const double size[] = {2, 1, 2};
  for (CellId cell : mesh.topology.cells()) {
    CHECK(grid->GetCellType(cell) == types[dimension - 1]);
    CHECK(grid->GetCell(cell)->GetNumberOfPoints() == (1 << dimension));
    // The nodes are the ones of this cell, and not of another one
    double bounds[6];
    grid->GetCellBounds(cell, bounds);
    for (int d = 0; d < dimension; d++)
      CHECK(bounds[2 * d + 1] - bounds[2 * d] == Catch::Approx(size[d]));
  }
}

TEST_CASE("Fields are exported", "[export]") {
  Mesh mesh = createCartesianGrid({0}, {4}, {2});
  MeshExporter exporter(mesh);

  auto field = makeField(mesh, [](const CellRef &j) { return position(j, 0); });
  exporter.appendField(field, "position");
  field(0, 0) = 1000; // already copied
  exporter.appendField(makeField(
      mesh, [](const NodeRef &r) { return matrix({{position(r, 0)}, {7}}); }));
  exporter.appendField(mesh.cellVolumes(), "volume");

  auto grid = saveAndRead(exporter);
  CHECK(grid->GetCellData()->GetNumberOfArrays() == 2);
  CHECK(grid->GetPointData()->GetNumberOfArrays() == 1);
  checkArray(grid->GetCellData()->GetArray("position"), {{1}, {3}});
  checkArray(grid->GetCellData()->GetArray("volume"), {{2}, {2}});
  checkArray(grid->GetPointData()->GetArray("field1"),
             {{0, 7}, {2, 7}, {4, 7}});
}

TEST_CASE("The solution of a system is exported", "[export]") {
  Mesh mesh = createCartesianGrid({0}, {4}, {2});
  auto system = assemble(mesh, 2, [](const CellUnknown &u, const CellRef &j) {
    return u(j) - matrix({{position(j, 0)}, {5}});
  });
  MeshExporter exporter(mesh);
  exporter.appendField(CellField(solve(system), 2), "u");
  auto grid = saveAndRead(exporter);
  checkArray(grid->GetCellData()->GetArray("u"), {{1, 5}, {3, 5}});

  // 4 values are not 3 rows per item
  CHECK_THROWS_AS(CellField(solve(system), 3), std::invalid_argument);
  CHECK_THROWS_AS(CellField(solve(system), 0), std::invalid_argument);
}

TEST_CASE("Wrong exports are rejected", "[export][checks]") {
  Mesh mesh = createCartesianGrid({0}, {4}, {2});
  Mesh finer = createCartesianGrid({0}, {4}, {3});
  MeshExporter exporter(mesh);
  auto ofCells = [](const CellRef &j) { return volume(j); };

  CHECK_THROWS_AS(exporter.appendField(makeField(finer, ofCells)),
                  std::invalid_argument);
  exporter.appendField(makeField(mesh, ofCells), "volume");
  CHECK_THROWS_AS(exporter.appendField(makeField(mesh, ofCells), "volume"),
                  std::invalid_argument);

  CHECK_THROWS_AS(exporter.save("result.txt"), std::invalid_argument);
  CHECK_THROWS_AS(exporter.save("/does/not/exist/result.vtu"),
                  std::runtime_error);
}

TEST_CASE("Export a time series", "[export]") {
  const auto folder = std::filesystem::temp_directory_path() /
                      ("flimfvm_series_" + std::to_string(getpid()));
  std::filesystem::create_directories(folder);
  Mesh mesh = createCartesianGrid({0, 0}, {1, 1}, {2, 2});
  MeshExporter exporter(mesh);

  REQUIRE_THROWS_AS(TimeSeriesExporter("flow.vtu"), std::invalid_argument);
  TimeSeriesExporter series((folder / "flow.pvd").string());
  series.save(exporter, 0);
  series.save(exporter, 0.25);
  REQUIRE_THROWS_AS(series.save(exporter, 0.25), std::invalid_argument);

  std::stringstream content;
  content << std::ifstream(folder / "flow.pvd").rdbuf();
  REQUIRE(content.str().find("timestep=\"0\" file=\"flow/0000.vtu\"") !=
          std::string::npos);
  REQUIRE(content.str().find("timestep=\"0.25\" file=\"flow/0001.vtu\"") !=
          std::string::npos);
  REQUIRE(content.str().find("0002") == std::string::npos);
  REQUIRE(std::filesystem::exists(folder / "flow" / "0000.vtu"));
  REQUIRE(std::filesystem::exists(folder / "flow" / "0001.vtu"));
  std::filesystem::remove_all(folder);
}
