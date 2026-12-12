#include "solver/bicgstab.hpp"
#include "solver/csr_matrix.hpp"
#include <cmath>
#include <sstream>
#include <stdexcept>

using Vector = DeviceView<double *>;

static double dot(const Vector &a, const Vector &b) {
  double res = 0;
  Kokkos::parallel_reduce(
      "BiCGStab::dot", a.extent(0),
      KOKKOS_LAMBDA(const size_t i, double &sum) { sum += a(i) * b(i); }, res);
  return res;
}

static double norm(const Vector &a) { return std::sqrt(dot(a, a)); }

// res = matrix * x
static void multiply(const CsrMatrix &matrix, const Vector &x,
                     const Vector &res) {
  Kokkos::parallel_for(
      "BiCGStab::multiply", matrix.amountRows(),
      KOKKOS_LAMBDA(const size_t row) {
        double sum = 0;
        for (size_t i = matrix.offsets(row); i < matrix.offsets(row + 1); i++)
          sum += matrix.values(i) * x(matrix.cols(i));
        res(row) = sum;
      });
}

// Preconditioner of Jacobi: dividing by the diagonal makes the unknowns
// comparable, so that less iterations are needed. Unlike better ones, all the
// rows are independent.
static Vector inverseDiagonal(const CsrMatrix &matrix) {
  Vector res("inverseDiagonal", matrix.amountRows());
  Kokkos::parallel_for(
      "BiCGStab::inverseDiagonal", matrix.amountRows(),
      KOKKOS_LAMBDA(const size_t row) {
        res(row) = 1; // without diagonal, the row is left unchanged
        for (size_t i = matrix.offsets(row); i < matrix.offsets(row + 1); i++)
          if (matrix.cols(i) == row && matrix.values(i) != 0)
            res(row) = 1 / matrix.values(i);
      });
  return res;
}

// res = a * b, for each element
static void multiplyElements(const Vector &a, const Vector &b,
                             const Vector &res) {
  Kokkos::parallel_for(
      "BiCGStab::precondition", a.extent(0),
      KOKKOS_LAMBDA(const size_t i) { res(i) = a(i) * b(i); });
}

// res = a + scale * b. `res` can be one of the others.
static void add(const Vector &a, double scale, const Vector &b,
                const Vector &res) {
  Kokkos::parallel_for(
      "BiCGStab::add", a.extent(0),
      KOKKOS_LAMBDA(const size_t i) { res(i) = a(i) + scale * b(i); });
}

static std::runtime_error notConverged(size_t iterations, double residual,
                                       double tolerance) {
  std::ostringstream message;
  message << "BiCGStab did not converge: after " << iterations
          << " iterations, the relative residual is " << residual
          << " instead of " << tolerance
          << ". The system may have no solution, or be badly conditioned.";
  return std::runtime_error(message.str());
}

/*
 * One run of BiCGStab, from the approximation `x`. It stops when it thinks that
 * the residual is below the target, when it cannot go on (the divisions below
 * have a null denominator) or when there are no iterations left. Returns the
 * amount of iterations.
 *
 * `residual` is b - A x at the beginning. It is then updated without being
 * computed again, so it slowly drifts from the actual one.
 */
static size_t iterate(const CsrMatrix &matrix, const Vector &inverse,
                      const Vector &x, const Vector &residual, double target,
                      size_t maxIterations) {
  const size_t size = x.extent(0);
  const Vector shadow("shadow", size), direction("direction", size);
  const Vector scaled("scaled", size), step("step", size);
  const Vector correction("correction", size);
  Kokkos::deep_copy(shadow, residual);
  Kokkos::deep_copy(direction, residual);
  const double shadowNorm = norm(shadow);
  double rho = dot(shadow, residual);

  // Almost orthogonal vectors: dividing by their product only amplifies errors
  auto isNull = [](double product, double scale) {
    return !(std::abs(product) > 1e-30 * scale) || !std::isfinite(product);
  };

  size_t iterations = 0;
  while (iterations < maxIterations) {
    iterations++;
    multiplyElements(inverse, direction, scaled);
    multiply(matrix, scaled, step);
    const double projection = dot(shadow, step);
    if (isNull(projection, shadowNorm * norm(step)))
      break;
    const double alpha = rho / projection;
    add(x, alpha, scaled, x);
    add(residual, -alpha, step, residual);
    if (norm(residual) <= target)
      break;

    // Second half: reduce what is left as much as possible
    multiplyElements(inverse, residual, scaled);
    multiply(matrix, scaled, correction);
    const double correctionNorm = dot(correction, correction);
    const double omega = dot(correction, residual) / correctionNorm;
    if (!std::isfinite(omega) || omega == 0)
      break;
    add(x, omega, scaled, x);
    add(residual, -omega, correction, residual);
    const double residualNorm = norm(residual);
    if (!(residualNorm > target))
      break;

    const double nextRho = dot(shadow, residual);
    if (isNull(nextRho, shadowNorm * residualNorm))
      break;
    const double beta = (nextRho / rho) * (alpha / omega);
    rho = nextRho;
    // direction = residual + beta * (direction - omega * step)
    add(direction, -omega, step, direction);
    add(residual, beta, direction, direction);
  }
  return iterations;
}

IterativeResult solveBiCGStab(const LinearSystemMatrix &sys,
                              const IterativeOptions &options) {
  const size_t size = sys.knowns.extent(0);
  const CsrMatrix matrix = toCsr(sys);
  const Vector knowns = toDevice(sys.knowns);
  const Vector inverse = inverseDiagonal(matrix);
  const Vector x("solution", size), residual("residual", size);
  // The best solution so far: a run can make it worse
  const Vector best("best", size);

  const double scale = norm(knowns);
  if (scale == 0) // x = 0 is exact
    return {toHost(x), 0, 0};
  if (!std::isfinite(scale))
    throw std::runtime_error("BiCGStab: the known terms are not finite");

  size_t iterations = 0;
  double bestResidual = 1; // of x = 0
  size_t runsWithoutProgress = 0;
  Kokkos::deep_copy(residual, knowns);
  while (bestResidual > options.tolerance) {
    if (iterations >= options.maxIterations || runsWithoutProgress >= 3)
      throw notConverged(iterations, bestResidual, options.tolerance);
    // Aim a bit lower, so that the drift does not cause another run
    iterations +=
        iterate(matrix, inverse, x, residual, 0.5 * options.tolerance * scale,
                options.maxIterations - iterations);

    // Start again from the actual residual
    multiply(matrix, x, residual);
    add(knowns, -1, residual, residual);
    const double current = norm(residual) / scale;
    runsWithoutProgress =
        current < 0.9 * bestResidual ? 0 : runsWithoutProgress + 1;
    if (current < bestResidual) {
      bestResidual = current;
      Kokkos::deep_copy(best, x);
    } else if (!std::isfinite(current)) {
      Kokkos::deep_copy(x, best);
      multiply(matrix, x, residual);
      add(knowns, -1, residual, residual);
    }
  }
  return {toHost(best), iterations, bestResidual};
}
