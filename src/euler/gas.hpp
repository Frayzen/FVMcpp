#pragma once

#include <array>
#include <cmath>

// Ratio of the specific heats of the air
constexpr double GAMMA = 1.4;

using Vector2 = std::array<double, 2>;

inline double dot(const Vector2 &a, const Vector2 &b) {
  return a[0] * b[0] + a[1] * b[1];
}

// Amount of mass, momentum (x and y) and energy, by unit of volume when it is a
// state or through a face when it is a flux
using Conserved = std::array<double, 4>;

// State of the gas at a given position
struct GasState {
  double density;
  Vector2 velocity;
  double pressure;

  double soundSpeed() const { return std::sqrt(GAMMA * pressure / density); }
  double mach() const {
    return std::sqrt(dot(velocity, velocity)) / soundSpeed();
  }
  double energy() const {
    return pressure / (GAMMA - 1) + density * dot(velocity, velocity) / 2;
  }
  // Constant along the flow as long as there is no shock
  double entropy() const { return pressure / std::pow(density, GAMMA); }
  bool isPhysical() const {
    return density > 0 && pressure > 0 && std::isfinite(density + pressure) &&
           std::isfinite(dot(velocity, velocity));
  }

  Conserved toConserved() const;
  static GasState fromConserved(const Conserved &conserved);
};

// Exact flux of the Euler equations through a face, for a unit normal
Conserved eulerFlux(const GasState &state, const Vector2 &normal);

/*
 * Flux through a face between two different states, from left to right along
 * the unit normal. This is the HLLC solver: the solution between both states is
 * approximated by 3 waves.
 */
Conserved hllcFlux(const GasState &left, const GasState &right,
                   const Vector2 &normal);

/*
 * Same with only 2 waves (HLL). It blurs what slides along the face, but does
 * not have the carbuncle, an instability of the strong shocks that are aligned
 * with the mesh.
 */
Conserved hllFlux(const GasState &left, const GasState &right,
                  const Vector2 &normal);
