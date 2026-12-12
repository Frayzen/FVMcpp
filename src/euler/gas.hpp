#pragma once

/*
 * The functions are called from the kernels: they must stay in the header,
 * since a GPU cannot call a function that is compiled in another file.
 */

#include "utils/memory.hpp"

// Ratio of the specific heats of the air
constexpr double GAMMA = 1.4;

using Vector2 = Kokkos::Array<double, 2>;

KOKKOS_INLINE_FUNCTION double dot(const Vector2 &a, const Vector2 &b) {
  return a[0] * b[0] + a[1] * b[1];
}

// Amount of mass, momentum (x and y) and energy, by unit of volume when it is a
// state or through a face when it is a flux
using Conserved = Kokkos::Array<double, 4>;

// State of the gas at a given position
struct GasState {
  double density;
  Vector2 velocity;
  double pressure;

  KOKKOS_FUNCTION double soundSpeed() const {
    return Kokkos::sqrt(GAMMA * pressure / density);
  }
  KOKKOS_FUNCTION double mach() const {
    return Kokkos::sqrt(dot(velocity, velocity)) / soundSpeed();
  }
  KOKKOS_FUNCTION double energy() const {
    return pressure / (GAMMA - 1) + density * dot(velocity, velocity) / 2;
  }
  // Constant along the flow as long as there is no shock
  KOKKOS_FUNCTION double entropy() const {
    return pressure / Kokkos::pow(density, GAMMA);
  }
  KOKKOS_FUNCTION bool isPhysical() const {
    return density > 0 && pressure > 0 &&
           Kokkos::isfinite(density + pressure) &&
           Kokkos::isfinite(dot(velocity, velocity));
  }

  KOKKOS_FUNCTION Conserved toConserved() const;
  KOKKOS_FUNCTION static GasState fromConserved(const Conserved &conserved);
};

KOKKOS_INLINE_FUNCTION Conserved GasState::toConserved() const {
  return {density, density * velocity[0], density * velocity[1], energy()};
}

KOKKOS_INLINE_FUNCTION GasState
GasState::fromConserved(const Conserved &conserved) {
  GasState res;
  res.density = conserved[0];
  res.velocity = {conserved[1] / conserved[0], conserved[2] / conserved[0]};
  res.pressure =
      (GAMMA - 1) *
      (conserved[3] - res.density * dot(res.velocity, res.velocity) / 2);
  return res;
}

// Exact flux of the Euler equations through a face, for a unit normal
KOKKOS_INLINE_FUNCTION Conserved eulerFlux(const GasState &state,
                                           const Vector2 &normal) {
  const double normalVelocity = dot(state.velocity, normal);
  const double mass = state.density * normalVelocity;
  return {mass, mass * state.velocity[0] + state.pressure * normal[0],
          mass * state.velocity[1] + state.pressure * normal[1],
          normalVelocity * (state.energy() + state.pressure)};
}

struct WaveSpeeds {
  double left;
  double right;
};

// Speed of the fastest waves between two states, to the left and to the right
KOKKOS_INLINE_FUNCTION WaveSpeeds waveSpeeds(const GasState &left,
                                             const GasState &right,
                                             const Vector2 &normal) {
  // Estimated with the average of Roe
  const double weightL = Kokkos::sqrt(left.density);
  const double weightR = Kokkos::sqrt(right.density);
  const double total = weightL + weightR;
  const double shareL = weightL / total, shareR = weightR / total;
  const Vector2 velocity = {
      shareL * left.velocity[0] + shareR * right.velocity[0],
      shareL * left.velocity[1] + shareR * right.velocity[1]};
  const double enthalpy =
      shareL * (left.energy() + left.pressure) / left.density +
      shareR * (right.energy() + right.pressure) / right.density;
  const double sound =
      Kokkos::sqrt((GAMMA - 1) * (enthalpy - dot(velocity, velocity) / 2));
  return {Kokkos::min(dot(left.velocity, normal) - left.soundSpeed(),
                      dot(velocity, normal) - sound),
          Kokkos::max(dot(right.velocity, normal) + right.soundSpeed(),
                      dot(velocity, normal) + sound)};
}

/*
 * Same with only 2 waves (HLL). It blurs what slides along the face, but does
 * not have the carbuncle, an instability of the strong shocks that are aligned
 * with the mesh.
 */
KOKKOS_INLINE_FUNCTION Conserved hllFlux(const GasState &left,
                                         const GasState &right,
                                         const Vector2 &normal) {
  const WaveSpeeds speeds = waveSpeeds(left, right, normal);
  const double speedL = speeds.left, speedR = speeds.right;
  if (speedL >= 0)
    return eulerFlux(left, normal);
  if (speedR <= 0)
    return eulerFlux(right, normal);
  const Conserved fluxL = eulerFlux(left, normal);
  const Conserved fluxR = eulerFlux(right, normal);
  const Conserved stateL = left.toConserved(), stateR = right.toConserved();
  Conserved res;
  for (size_t i = 0; i < res.size(); i++)
    res[i] = (speedR * fluxL[i] - speedL * fluxR[i] +
              speedL * speedR * (stateR[i] - stateL[i])) /
             (speedR - speedL);
  return res;
}

/*
 * Flux through a face between two different states, from left to right along
 * the unit normal. This is the HLLC solver: the solution between both states is
 * approximated by 3 waves.
 */
KOKKOS_INLINE_FUNCTION Conserved hllcFlux(const GasState &left,
                                          const GasState &right,
                                          const Vector2 &normal) {
  const double velocityL = dot(left.velocity, normal);
  const double velocityR = dot(right.velocity, normal);
  const WaveSpeeds speeds = waveSpeeds(left, right, normal);
  const double speedL = speeds.left, speedR = speeds.right;
  if (speedL >= 0)
    return eulerFlux(left, normal);
  if (speedR <= 0)
    return eulerFlux(right, normal);

  const double massL = left.density * (speedL - velocityL);
  const double massR = right.density * (speedR - velocityR);
  const double contact =
      (right.pressure - left.pressure + massL * velocityL - massR * velocityR) /
      (massL - massR);

  const bool isLeft = contact >= 0;
  const GasState &state = isLeft ? left : right;
  const double speed = isLeft ? speedL : speedR;
  const double mass = isLeft ? massL : massR;
  const double normalVelocity = isLeft ? velocityL : velocityR;

  const double density = mass / (speed - contact);
  const double jump = contact - normalVelocity;
  const Conserved between = {
      density, density * (state.velocity[0] + jump * normal[0]),
      density * (state.velocity[1] + jump * normal[1]),
      density * (state.energy() / state.density +
                 jump * (contact + state.pressure / mass))};
  const Conserved outside = state.toConserved();
  Conserved res = eulerFlux(state, normal);
  for (size_t i = 0; i < res.size(); i++)
    res[i] += speed * (between[i] - outside[i]);
  return res;
}
