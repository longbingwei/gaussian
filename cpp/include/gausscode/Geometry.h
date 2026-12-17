#ifndef GAUSSCODE_GEOMETRY_H
#define GAUSSCODE_GEOMETRY_H

#include <vector>

namespace gausscode {

// Geometry of the A-body intrinsic space: Jacobi transformation J^T
// (A x d), pair unit directions n_ij (lexicographic pairs) and pair
// frames (rows 0..d-2 spectators, last row n_ij). CG_FewBody [eq:H],
// [eq:pair-direction]. Matches model.geometry.
class Geometry {
 public:
  explicit Geometry(int particles);

  int particles() const { return fParticles; }
  int dim() const { return fDim; }
  int nPairs() const { return fPairs; }

  // Row-major A x d: row i is the i-th row of the Python array jacobi =
  // helmert(A).T.
  const std::vector<double> &jacobiT() const { return fJacobi; }
  // Row-major nPairs x d: unit pair directions n_ij.
  const std::vector<double> &directions() const { return fDirections; }
  // nPairs x d x d row-major pair frames (orthonormal rows).
  const std::vector<double> &frames() const { return fFrames; }

 private:
  int fParticles{0};
  int fDim{0};
  int fPairs{0};
  std::vector<double> fJacobi;
  std::vector<double> fDirections;
  std::vector<double> fFrames;
};

} // namespace gausscode

#endif
