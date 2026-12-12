#include "contour_reader.hpp"

#include <filesystem>
#include <stdexcept>

#include <vtkCell.h>
#include <vtkCellType.h>
#include <vtkNew.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

Contour readContour(const std::string &filename) {
  if (!std::filesystem::exists(filename))
    throw std::runtime_error("Cannot read \"" + filename +
                             "\": the file does not exist");
  vtkNew<vtkXMLUnstructuredGridReader> reader;
  reader->SetFileName(filename.c_str());
  reader->Update();
  vtkUnstructuredGrid *grid = reader->GetOutput();
  if (grid->GetNumberOfCells() != 1 || (grid->GetCellType(0) != VTK_POLY_LINE &&
                                        grid->GetCellType(0) != VTK_POLYGON))
    throw std::runtime_error("Cannot read \"" + filename +
                             "\": it must contain a single polyline or "
                             "polygon");

  Contour res;
  vtkIdList *points = grid->GetCell(0)->GetPointIds();
  for (vtkIdType i = 0; i < points->GetNumberOfIds(); i++) {
    const double *coords = grid->GetPoint(points->GetId(i));
    res.push_back({coords[0], coords[1]});
  }
  return res;
}
