// Jacobi coordinates and pair frames for A=2..6 primitives
// (CG_FewBody [eq:H], [eq:pair-direction]).
#include "gausscode/Geometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace gausscode {

Geometry::Geometry(int particles)
    : fParticles(particles), fDim(particles - 1),
      fPairs(particles * (particles - 1) / 2) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("Geometry supports A=2..6");
  const int A = particles, d = fDim;
  // J^T (A x d): Helmert row k has 1/sqrt(k(k+1)) in columns 0..k and
  // -(k+1)/sqrt(k(k+1)) in column k+1; the A rows are orthonormal, so
  // J^T J = I_d.
  // Row-major storage: jacobi[i*d+k] = helmert[k][i].
  fJacobi.assign((size_t)A * d, 0.0);
  for (int k = 0; k < d; ++k) {
    const int m = k + 1;
    const double s = 1.0 / std::sqrt((double)m * (m + 1));
    for (int i = 0; i <= k; ++i)
      fJacobi[(size_t)i * d + k] = s;
    fJacobi[(size_t)(k + 1) * d + k] = -m * s;
  }
  // Lexicographic pairs i<j: r_i - r_j = sqrt(2) X^T n_ij, so
  // n_ij = (J_i - J_j)/sqrt(2) is a unit vector in the intrinsic space.
  for (int i = 0; i < A; ++i)
    for (int j = i + 1; j < A; ++j)
      for (int k = 0; k < d; ++k)
        fDirections.push_back(
            (fJacobi[(size_t)i * d + k] - fJacobi[(size_t)j * d + k]) /
            std::sqrt(2.0));
  // Frames: rows 0..d-2 orthonormal complement of n_ij, last row n_ij.
  // Gram-Schmidt over the coordinate axes with two passes (reorthogonalize)
  // and a norm guard; the last row is n_ij so pair coordinates are in the
  // last component of every frame.
  fFrames.assign((size_t)fPairs * d * d, 0.0);
  for (int p = 0; p < fPairs; ++p) {
    const double *n = &fDirections[(size_t)p * d];
    double *F = &fFrames[(size_t)p * d * d];
    int row = 0;
    for (int e = 0; e < d && row < d - 1; ++e) {
      double v[5] = {0, 0, 0, 0, 0};
      v[e] = 1.0;
      // Two projection passes remove the n_ij and previous-row components.
      for (int pass = 0; pass < 2; ++pass) {
        double dotN = 0.0;
        for (int k = 0; k < d; ++k)
          dotN += v[k] * n[k];
        for (int k = 0; k < d; ++k)
          v[k] -= dotN * n[k];
        for (int r = 0; r < row; ++r) {
          double dotR = 0.0;
          for (int k = 0; k < d; ++k)
            dotR += v[k] * F[r * d + k];
          for (int k = 0; k < d; ++k)
            v[k] -= dotR * F[r * d + k];
        }
      }
      double norm = 0.0;
      for (int k = 0; k < d; ++k)
        norm += v[k] * v[k];
      // Skip directions already covered by earlier frame rows; a full
      // d-dimensional basis must provide exactly d-1 complement rows.
      if (norm > 1e-8) {
        const double inv = 1.0 / std::sqrt(norm);
        for (int k = 0; k < d; ++k)
          F[row * d + k] = v[k] * inv;
        ++row;
      }
    }
    if (row != d - 1)
      throw std::runtime_error("Geometry frame construction failed");
    for (int k = 0; k < d; ++k)
      F[(d - 1) * d + k] = n[k];
  }
}

} // namespace gausscode
