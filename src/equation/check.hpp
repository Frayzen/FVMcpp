#pragma once

#include <stdexcept>
#include <string>

/*
 * Runtime check of what the user wrote in an equation. Unlike assert, it stays
 * active in release builds: a malformed equation must never be assembled.
 */
inline void checkEquation(bool condition, const std::string &message) {
  if (!condition)
    throw std::invalid_argument("Invalid equation: " + message);
}
