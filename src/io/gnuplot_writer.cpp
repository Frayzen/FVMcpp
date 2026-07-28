#include "gnuplot_writer.hpp"
#include "mesh/geometry.hpp"
#include "mesh/mesh.hpp"
#include "mesh/topology/topology.hpp"
#include "pch.hpp"

void writeSolution(std::string filename, Mesh &mesh, CellArray<double> res) {
  std::ofstream out(filename);

  out << "# ";
  static char dimChars[] = {'x', 'y', 'z'};
  for (int i = 0; i < mesh.getGeometry().dimension; i++)
    out << dimChars[i] << " ";
  for (size_t c = 0; c < res.getItemSize(); ++c)
    out << "u" << c << " ";
  out << '\n';

  for (CellId cellId : mesh.getTopology().cells()) {

    auto coord = mesh.cellBarycenters()[cellId];
    for (size_t i = 0; i < coord.size; i++)
      out << coord[i] << " ";

    for (size_t c = 0; c < res.getItemSize(); ++c)
      out << res(cellId, c) << " ";

    out << '\n';
  }
}
