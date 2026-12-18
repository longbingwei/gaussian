#ifndef GAUSSCODE_KERNEL_H
#define GAUSSCODE_KERNEL_H

#include <vector>

namespace gausscode {

// Eight symmetric (n, n) kernel slots in slot-major order:
// data[k*n*n + i*n + j]; k = 4*ell + slot with slot 0..3 = overlap N,
// T/K, V/g, rho^2 (CG_FewBody [eq:scalar], [eq:linear], [eq:pair],
// [eq:local-pair], [eq:valence-exchange]).
struct Slots {
  int shapes{0};
  std::vector<double> data;

  const double *slot(int k) const {
    return data.data() + (size_t)k * shapes * shapes;
  }
  double at(int k, int i, int j) const {
    return data[((size_t)k * shapes + i) * shapes + j];
  }
};

// Typed view of the C++17 kernel GaussianKernel.cpp (extern "C"
// make_matrices).
Slots runKernel(int dim, int shapes, const std::vector<int> &offsets,
                const std::vector<double> &widths,
                const std::vector<double> &vectors,
                const std::vector<double> &weights,
                const std::vector<double> &frames, double rangeFm,
                bool separable);

} // namespace gausscode

#endif
