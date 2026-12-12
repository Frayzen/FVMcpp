#include "gas.hpp"
#include <algorithm>
#include <utility>

Conserved GasState::toConserved() const {
  return {density, density * velocity[0], density * velocity[1], energy()};
}

GasState GasState::fromConserved(const Conserved &conserved) {
  GasState res;
  res.density = conserved[0];
  res.velocity = {conserved[1] / conserved[0], conserved[2] / conserved[0]};
  res.pressure =
      (GAMMA - 1) *
      (conserved[3] - res.density * dot(res.velocity, res.velocity) / 2);
  return res;
}

Conserved eulerFlux(const GasState &state, const Vector2 &normal) {
  const double normalVelocity = dot(state.velocity, normal);
  const double mass = state.density * normalVelocity;
  return {mass, mass * state.velocity[0] + state.pressure * normal[0],
          mass * state.velocity[1] + state.pressure * normal[1],
          normalVelocity * (state.energy() + state.pressure)};
}

// Speed of the fastest waves between two states, to the left and to the right
static std::pair<double, double>
waveSpeeds(const GasState &left, const GasState &right, const Vector2 &normal) {
  // Estimated with the average of Roe
  const double weightL = std::sqrt(left.density);
  const double weightR = std::sqrt(right.density);
  auto average = [&](double a, double b) {
    return (weightL * a + weightR * b) / (weightL + weightR);
  };
  const Vector2 velocity = {average(left.velocity[0], right.velocity[0]),
                            average(left.velocity[1], right.velocity[1])};
  const double enthalpy =
      average((left.energy() + left.pressure) / left.density,
              (right.energy() + right.pressure) / right.density);
  const double sound =
      std::sqrt((GAMMA - 1) * (enthalpy - dot(velocity, velocity) / 2));
  return {std::min(dot(left.velocity, normal) - left.soundSpeed(),
                   dot(velocity, normal) - sound),
          std::max(dot(right.velocity, normal) + right.soundSpeed(),
                   dot(velocity, normal) + sound)};
}

Conserved hllFlux(const GasState &left, const GasState &right,
                  const Vector2 &normal) {
  const auto [speedL, speedR] = waveSpeeds(left, right, normal);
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

Conserved hllcFlux(const GasState &left, const GasState &right,
                   const Vector2 &normal) {
  const double velocityL = dot(left.velocity, normal);
  const double velocityR = dot(right.velocity, normal);
  const auto [speedL, speedR] = waveSpeeds(left, right, normal);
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
