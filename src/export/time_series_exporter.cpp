#include "time_series_exporter.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

TimeSeriesExporter::TimeSeriesExporter(const std::string &filename)
    : filename(filename) {
  // CHECK: ParaView relies on the extension to know how to read the file
  if (std::filesystem::path(filename).extension() != ".pvd")
    throw std::invalid_argument("Cannot export to \"" + filename +
                                "\": the extension must be .pvd");
}

void TimeSeriesExporter::save(const MeshExporter &exporter, double time) {
  // CHECK: ParaView needs the times to be ordered, and shows only one of the
  // files that have the same time
  if (!std::isfinite(time) || (!saved.empty() && time <= saved.back().first))
    throw std::invalid_argument("Cannot export to \"" + filename +
                                "\": the time must increase");

  const std::filesystem::path path(filename);
  const std::filesystem::path folder = path.parent_path() / path.stem();
  std::error_code error;
  std::filesystem::create_directories(folder, error);
  if (error)
    throw std::runtime_error("Cannot create the folder \"" + folder.string() +
                             "\"");
  std::ostringstream name;
  name << std::setw(4) << std::setfill('0') << saved.size() << ".vtu";
  exporter.save((folder / name.str()).string());
  // Relative to the .pvd file, so that both can be moved
  saved.emplace_back(time, (path.stem() / name.str()).generic_string());

  std::ofstream file(path);
  file << std::setprecision(std::numeric_limits<double>::max_digits10)
       << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" "
          "version=\"0.1\">\n  <Collection>\n";
  for (const auto &[savedTime, savedFile] : saved)
    file << "    <DataSet timestep=\"" << savedTime << "\" file=\"" << savedFile
         << "\"/>\n";
  file << "  </Collection>\n</VTKFile>\n";
  file.close();
  if (!file)
    throw std::runtime_error("Cannot write \"" + filename + "\"");
}
