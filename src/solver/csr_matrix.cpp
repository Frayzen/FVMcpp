#include "solver/csr_matrix.hpp"
#include <stdexcept>

// Transform the amounts in offsets(1), offsets(2)... into positions, and return
// the total
static size_t sumAmounts(const DeviceView<size_t *> &offsets) {
  size_t total = 0;
  Kokkos::parallel_scan(
      "Csr::offsets", offsets.extent(0),
      KOKKOS_LAMBDA(const size_t i, size_t &sum, const bool isFinal) {
        sum += offsets(i);
        if (isFinal)
          offsets(i) = sum;
      },
      total);
  return total;
}

// Each row gets the ids of its coefficients, ordered by column, then by id
static DeviceView<size_t *> groupByRow(const DeviceView<uint32_t *> &rows,
                                       const DeviceView<uint32_t *> &cols,
                                       const DeviceView<size_t *> &offsets) {
  const size_t amountRows = offsets.extent(0) - 1;
  DeviceView<size_t *> ids("ids", rows.extent(0));
  DeviceView<size_t *> filled("filled", amountRows);
  Kokkos::parallel_for(
      "Csr::group", rows.extent(0), KOKKOS_LAMBDA(const size_t id) {
        const size_t row = rows(id);
        const size_t position =
            Kokkos::atomic_fetch_add(&filled(row), size_t(1));
        ids(offsets(row) + position) = id;
      });
  // The order above depends on the threads. Sorting by id as well makes the sum
  // of the duplicates always the same, down to the last digit. The rows are
  // short, so an insertion sort is enough.
  Kokkos::parallel_for(
      "Csr::sortRows", amountRows, KOKKOS_LAMBDA(const size_t row) {
        for (size_t i = offsets(row) + 1; i < offsets(row + 1); i++) {
          const size_t id = ids(i);
          size_t position = i;
          while (position > offsets(row)) {
            const size_t before = ids(position - 1);
            if (cols(before) < cols(id) ||
                (cols(before) == cols(id) && before < id))
              break;
            ids(position) = before;
            position--;
          }
          ids(position) = id;
        }
      });
  return ids;
}

static void checkInside(const DeviceView<uint32_t *> &rows,
                        const DeviceView<uint32_t *> &cols, size_t size) {
  size_t amountOutside = 0;
  Kokkos::parallel_reduce(
      "Csr::checkInside", rows.extent(0),
      KOKKOS_LAMBDA(const size_t id, size_t &sum) {
        if (rows(id) >= size || cols(id) >= size)
          sum++;
      },
      amountOutside);
  if (amountOutside > 0)
    throw std::invalid_argument(
        "The linear system has coefficients that are out of the matrix");
}

CsrMatrix toCsr(const LinearSystemMatrix &sys) {
  const size_t amountRows = sys.knowns.extent(0);
  const DeviceView<uint32_t *> rows = toDevice(sys.rows);
  const DeviceView<uint32_t *> cols = toDevice(sys.cols);
  const DeviceView<double *> coeffs = toDevice(sys.coeffs);
  checkInside(rows, cols, amountRows);

  DeviceView<size_t *> offsets("offsets", amountRows + 1);
  Kokkos::parallel_for(
      "Csr::count", rows.extent(0), KOKKOS_LAMBDA(const size_t id) {
        Kokkos::atomic_inc(&offsets(size_t(rows(id)) + 1));
      });
  sumAmounts(offsets);
  const DeviceView<size_t *> ids = groupByRow(rows, cols, offsets);

  // Same thing, without the duplicates that are now next to each other
  CsrMatrix res;
  const DeviceView<size_t *> mergedOffsets("offsets", amountRows + 1);
  Kokkos::parallel_for(
      "Csr::countMerged", amountRows, KOKKOS_LAMBDA(const size_t row) {
        size_t amount = 0;
        for (size_t i = offsets(row); i < offsets(row + 1); i++)
          if (i == offsets(row) || cols(ids(i)) != cols(ids(i - 1)))
            amount++;
        mergedOffsets(row + 1) = amount;
      });
  const size_t amountMerged = sumAmounts(mergedOffsets);
  const DeviceView<uint32_t *> mergedCols("cols", amountMerged);
  const DeviceView<double *> mergedValues("values", amountMerged);
  Kokkos::parallel_for(
      "Csr::merge", amountRows, KOKKOS_LAMBDA(const size_t row) {
        size_t next = mergedOffsets(row);
        for (size_t i = offsets(row); i < offsets(row + 1); i++) {
          const size_t id = ids(i);
          if (i == offsets(row) || cols(id) != cols(ids(i - 1)))
            mergedCols(next++) = cols(id);
          mergedValues(next - 1) += coeffs(id);
        }
      });
  res.offsets = mergedOffsets;
  res.cols = mergedCols;
  res.values = mergedValues;
  return res;
}
