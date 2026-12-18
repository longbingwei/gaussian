#ifndef GAUSSCODE_GEOMETRY_H
#define GAUSSCODE_GEOMETRY_H

#include <vector>

namespace gausscode {

// Geometry of the A-body intrinsic space: Jacobi transformation J^T
// (A x d), pair unit directions n_ij (lexicographic pairs) and pair
// frames (rows 0..d-2 spectators, last row n_ij). CG_FewBody [eq:H],
// [eq:pair-direction]. Matches model.geometry.
//
// Storage is row-major. J^T has A rows in the intrinsic dimension d=A-1 with
// orthonormal rows; pair i<j is stored at index i<j in lexicographic order
// and satisfies r_i - r_j = sqrt(2) X^T n_ij. Each frame is an orthogonal
// d x d change of basis whose last row is the pair direction.
class Geometry {
 public:
  explicit Geometry(int particles);

  int particles() const { return fParticles; }
  int dim() const { return fDim; }
  int nPairs() const { return fPairs; }

  // Row-major A x d: row i is the i-th row of the legacy jacobi =
  // helmert(A).T (row k of the Helmert matrix is intrinsic axis k).
  const std::vector<double> &jacobiT() const { return fJacobi; }
  // Row-major nPairs x d: unit pair directions n_ij.
  const std::vector<double> &directions() const { return fDirections; }
  // nPairs x d x d row-major pair frames (orthonormal rows; last row n_ij).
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
