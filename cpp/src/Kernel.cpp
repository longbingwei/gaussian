// Typed C++ wrapper around the shared Gaussian kernel entry point
// make_matrices (cpp/src/GaussianKernel.cpp). It validates buffer sizes,
// allocates the legacy-shaped raw output and reorders it slot-major.
#include "gausscode/Kernel.h"

#include <stdexcept>

#include "gausscode/Memory.h"

// Legacy ABI: raw output is indexed (i*count + j)*8 + k.
extern "C" void make_matrices(int d, int count, const int *offsets,
                              const double *widths, const double *vectors,
                              const double *weights, const double *pairFrames,
                              double range, int separable, double *out);

namespace gausscode {

Slots runKernel(int dim, int shapes, const std::vector<int> &offsets,
                const std::vector<double> &widths,
                const std::vector<double> &vectors,
                const std::vector<double> &weights,
                const std::vector<double> &frames, double rangeFm,
                bool separable) {
  // Defensive checks so a malformed caller never indexes outside the kernel
  // templates (d=1..5) or its precomputed pair frames.
  if (dim < 1 || dim > 5)
    throw std::invalid_argument("unsupported intrinsic dimension");
  if (shapes < 1)
    throw std::invalid_argument("shapes must be positive");
  if ((int)offsets.size() != shapes + 1)
    throw std::invalid_argument("offsets must have shapes+1 entries");
  // Stored ket entries are the concatenated offsets[j]..offsets[j+1]-1;
  // nondecreasing offsets ensure every shape owns a valid range.
  const int entries = offsets[shapes];
  if (entries < 0 || offsets[0] != 0)
    throw std::invalid_argument("invalid ket entry offsets");
  for (int j = 0; j < shapes; ++j)
    if (offsets[j + 1] < offsets[j])
      throw std::invalid_argument("invalid ket entry offsets");
  if ((int)widths.size() != entries * dim * dim ||
      (int)vectors.size() != entries * dim || (int)weights.size() != entries ||
      (int)frames.size() != dim * (dim + 1) / 2 * dim * dim)
    throw std::invalid_argument("kernel buffers do not match offsets");
  Slots slots;
  slots.shapes = shapes;
  // Size_t slot count: 8 * shapes^2 doubles (checked against overflow).
  // raw stays in the legacy kernel layout; slots.data below is (k, i, j).
  std::vector<double> raw(
      checkedProduct3((size_t)shapes, (size_t)shapes, 8, "kernel slots"), 0.0);
  make_matrices(dim, shapes, offsets.data(), widths.data(), vectors.data(),
                weights.data(), frames.data(), rangeFm, separable ? 1 : 0,
                raw.data());
  // raw layout (i*count + j)*8 + k -> slot-major (k*count + i)*count + j.
  slots.data.resize(raw.size());
  for (int i = 0; i < shapes; ++i)
    for (int j = 0; j < shapes; ++j)
      for (int k = 0; k < 8; ++k)
        slots.data[((size_t)k * shapes + i) * shapes + j] =
            raw[((size_t)i * shapes + j) * 8 + k];
  return slots;
}

} // namespace gausscode
