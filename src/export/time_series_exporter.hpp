#pragma once

#include "export/mesh_exporter.hpp"
#include <string>
#include <utility>
#include <vector>

/*
 * Save the evolution in time of some fields, as a .pvd file that ParaView opens
 * as an animation:
 *
 *   TimeSeriesExporter series("flow.pvd");
 *   for (...) {
 *     MeshExporter exporter(mesh);
 *     exporter.appendField(temperature, "temperature");
 *     series.save(exporter, time);
 *   }
 *
 * The .pvd file is only a list: the values are in the folder of the same name
 * (flow/0000.vtu, flow/0001.vtu...), that must be kept next to it. It is
 * updated by each call to `save`, so it can be opened before the end of the
 * computation.
 *
 * The files of a previous series with the same name are replaced. If it was
 * longer, its last files stay in the folder but are not in the list.
 */
class TimeSeriesExporter {
public:
  // Throws std::invalid_argument if the extension is not .pvd
  TimeSeriesExporter(const std::string &filename);

  // Throws std::invalid_argument if the time is not after the previous one, and
  // std::runtime_error if a file cannot be written
  void save(const MeshExporter &exporter, double time);

private:
  std::string filename;
  std::vector<std::pair<double, std::string>> saved; // time and file
};
