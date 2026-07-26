#include <cassert>
#include <cstdint>
#include <iomanip>
#include <ostream>
#include <vector>

class LinearSystemMatrix {
private:
  std::vector<double> knowns;
  std::vector<double> coeffs;
  std::vector<uint32_t> rows;
  std::vector<uint32_t> cols;

public:
  const size_t amountUnknownPerCell;

  LinearSystemMatrix(size_t nbCoeffInMat, size_t nbKnowns,
                     size_t amountUnknownPerCell)
      : knowns(nbKnowns), coeffs(nbCoeffInMat), rows(nbCoeffInMat),
        cols(nbCoeffInMat), amountUnknownPerCell(amountUnknownPerCell) {};

  void set(size_t id, double value, uint32_t row, uint32_t col) {
    assert(id < coeffs.size());
    assert(id < rows.size());
    assert(id < cols.size());
    coeffs[id] = value;
    rows[id] = row;
    cols[id] = col;
  }

  void setKnown(size_t id, double value) {
    assert(id < knowns.size());
    knowns[id] = value;
  }

  const double &get(size_t id) const { return coeffs[id]; }

  std::vector<double> getKnowns() const { return knowns; }

  std::vector<double> getCoeffs() const { return coeffs; }

  std::vector<uint32_t> getRows() const { return rows; }

  std::vector<uint32_t> getCols() const { return cols; }
  friend std::ostream &operator<<(std::ostream &os,
                                  const LinearSystemMatrix &mat);
};

inline std::ostream &operator<<(std::ostream &os,
                                const LinearSystemMatrix &mat) {
  os << "LinearSystemMatrix\n";
  os << "==================\n";

  // Determine matrix size.
  uint32_t n = 0;
  for (size_t i = 0; i < mat.coeffs.size(); ++i)
    n = std::max(n, std::max(mat.rows[i], mat.cols[i]) + 1);

  // Build dense matrix.
  std::vector<std::vector<double>> dense(n, std::vector<double>(n, 0.0));

  os << "\nCOO entries:\n";
  for (size_t i = 0; i < mat.coeffs.size(); ++i) {
    os << "  (" << mat.rows[i] << ", " << mat.cols[i] << ") = " << mat.coeffs[i]
       << '\n';

    // Sum duplicates like Eigen::setFromTriplets().
    dense[mat.rows[i]][mat.cols[i]] += mat.coeffs[i];
  }

  os << "\nDense matrix:\n";
  for (uint32_t i = 0; i < n; ++i) {
    for (uint32_t j = 0; j < n; ++j)
      os << std::setw(8) << dense[i][j];
    os << '\n';
  }

  os << "\nRight-hand side:\n";
  for (size_t i = 0; i < mat.knowns.size(); ++i)
    os << "  b[" << i << "] = " << mat.knowns[i] << '\n';

  return os;
}
