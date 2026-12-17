#include "gausscode/Kernel.h"

#include <stdexcept>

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
  if ((int)offsets.size() != shapes + 1)
    throw std::invalid_argument("offsets must have shapes+1 entries");
  Slots slots;
  slots.shapes = shapes;
  std::vector<double> raw((size_t)shapes * shapes * 8, 0.0);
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
