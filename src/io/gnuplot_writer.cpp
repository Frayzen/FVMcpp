#include "gnuplot_writer.hpp"
#include <fstream>

void writeSolution(std::string filename, Mesh mesh, CellArray<double> res) {
  std::ofstream out(filename);

  out << "# ";
  static char dimChars[] = {'x', 'y', 'z'};
  for (int i = 0; i < mesh.geometry.dimension; i++)
    out << dimChars[i] << " ";
  for (size_t c = 0; c < res.getItemSize(); ++c)
    out << "u" << c << " ";
  out << '\n';

  for (CellId cellId : mesh.topology.cells()) {

    auto coord = mesh.cellBarycenters()[cellId];
    for (size_t i = 0; i < coord.size; i++)
      out << coord[i] << " ";

    for (size_t c = 0; c < res.getItemSize(); ++c)
      out << res(cellId, c) << " ";

    out << '\n';
  }
}
