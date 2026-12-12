#include "euler/wind_tunnel.hpp"
#include "export/time_series_exporter.hpp"
#include "import/contour_reader.hpp"

#include <exception>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

static double toNumber(const std::string &text) {
  size_t length = 0;
  double res = 0;
  try {
    res = std::stod(text, &length);
  } catch (const std::logic_error &) {
    length = 0;
  }
  if (length == 0 || length != text.size())
    throw std::invalid_argument("\"" + text + "\" is not a number");
  return res;
}

static void appendFields(MeshExporter &exporter, const WindTunnel &tunnel) {
  exporter.appendField(tunnel.solver.mach(), "mach");
  exporter.appendField(tunnel.solver.velocity(), "velocity");
  exporter.appendField(tunnel.solver.density(), "density");
  exporter.appendField(tunnel.solver.pressure(), "pressure");
  exporter.appendField(tunnel.pressureCoefficient(), "pressure_coefficient");
}

// Evolution in time, saved in wind_tunnel.pvd
static void runInTime(WindTunnel &tunnel, double duration) {
  constexpr size_t IMAGES = 100;
  TimeSeriesExporter series("wind_tunnel.pvd");
  for (size_t image = 0; image <= IMAGES; image++) {
    if (image > 0)
      tunnel.solver.advance(duration / IMAGES);
    MeshExporter exporter(tunnel.mesh);
    appendFields(exporter, tunnel);
    series.save(exporter, tunnel.solver.time());
    if (image > 0 && image % 10 == 0)
      std::cout << "Time " << tunnel.solver.time() << " / " << duration
                << ": lift " << tunnel.forces().lift << ", drag "
                << tunnel.forces().drag << std::endl;
  }
  std::cout << "Saved in wind_tunnel.pvd\n";
}

// Only the final flow, saved in wind_tunnel.vtu
static bool runSteady(WindTunnel &tunnel) {
  auto result = tunnel.solver.solve(1e-4, 20000, [](size_t step, double res) {
    if (step % 500 == 0)
      std::cout << "Step " << step << ": residual " << res << std::endl;
  });
  std::cout << (result.converged ? "Converged" : "NOT CONVERGED") << " after "
            << result.steps << " steps\n";
  MeshExporter exporter(tunnel.mesh);
  appendFields(exporter, tunnel);
  exporter.save("wind_tunnel.vtu");
  std::cout << "Saved in wind_tunnel.vtu\n";
  return result.converged;
}

/*
 * Air flowing around an airfoil in a wind tunnel:
 *
 *   wind_tunnel <contour.vtu> [mach] [angle of attack in degrees] [duration]
 *
 * The duration is the amount of times that the incoming air crosses the tunnel,
 * or `steady` to only compute the final flow.
 */
int main(int argc, char **argv) {
  // Starts Kokkos, and stops it once everything else is destroyed. It removes
  // its own options (--kokkos-num-threads=4...) from the arguments.
  Kokkos::ScopeGuard kokkos(argc, argv);

  if (argc < 2 || argc > 5) {
    std::cerr << "Usage: " << argv[0]
              << " <contour.vtu> [mach = 0.5] [angle in degrees = 0] "
                 "[crossings of the tunnel = 1 | steady]\n";
    return 1;
  }
  try {
    WindTunnelOptions options;
    if (argc > 2)
      options.mach = toNumber(argv[2]);
    if (argc > 3)
      options.mesh.angleOfAttack = toNumber(argv[3]) * std::numbers::pi / 180;
    const bool isSteady = argc > 4 && std::string(argv[4]) == "steady";
    const double crossings = argc > 4 && !isSteady ? toNumber(argv[4]) : 1;
    if (!(crossings > 0))
      throw std::invalid_argument("The duration must be positive");

    WindTunnel tunnel(readContour(argv[1]), options);
    std::cout << "Mesh: " << tunnel.mesh.topology.numCells() << " cells\n";

    bool isSuccess = true;
    if (isSteady)
      isSuccess = runSteady(tunnel);
    else
      // The speed of the sound is 1
      runInTime(tunnel, 8 * crossings *
                            (options.mesh.upper[0] - options.mesh.lower[0]) /
                            options.mach);

    auto [lift, drag] = tunnel.forces();
    std::cout << "Lift coefficient: " << lift << "\n"
              << "Drag coefficient: " << drag << "\n"
              << "Stagnation pressure coefficient: "
              << tunnel.stagnationCoefficient() << std::endl;
    return isSuccess ? 0 : 1;
  } catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
    return 1;
  }
}
