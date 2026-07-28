#pragma once

// STL Headers you use everywhere
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <ostream>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

// External Libraries - these are expensive to parse
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

template class std::vector<double>;
template class std::vector<uint32_t>;
