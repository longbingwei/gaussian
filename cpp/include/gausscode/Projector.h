#ifndef GAUSSCODE_PROJECTOR_H
#define GAUSSCODE_PROJECTOR_H

#include <vector>

namespace gausscode {

// One-primitive Gaussian separable subset projector (plan sec. 5 P3,
// CG_FewBody [eq:multi-project]): for r = b-1 internal rows, frame U
// (d x r) and spectator frame L (d x (d-r)):
//   D = I - U U^T, M_B = kappa I_r + U^T B U, W_B = D B U,
//   B' = D B D + kappa U U^T - W_B M_B^-1 W_B^T,
//   v' = D v - W_B M_B^-1 U^T v, A_B = [(2 kappa)^r / det M_B]^(3/2).
struct ProjectedSubset {
  int internal{0};               // r = b - 1
  double amplitude{0.0};         // A_B
  std::vector<double> width;     // B' (d x d row-major)
  std::vector<double> direction; // v' (d)
};

// Internal frame U (d x r) and spectator frame L (d x (d-r)), row-major,
// for each of the C(A,b) unordered subsets in lexicographic order. U
// columns are the subset's Jacobi directions, L spans the orthogonal
// complement.
struct SubsetFrames {
  int particles{0};
  int bodyRank{0};
  int dim{0};
  int internal{0};
  std::vector<std::vector<int>> subsets;
  std::vector<double> U; // nsubset x d x r
  std::vector<double> L; // nsubset x d x (d-r)
};

SubsetFrames subsetFrames(int particles, int bodyRank);

ProjectedSubset projectSubset(const double *B, const double *v, int d,
                              const double *U, const double *L, int r,
                              double kappa);

// Small dense SPD algebra (LDL^T): determinant of an s x s symmetric
// matrix, and the solve A x = b (throws when a pivot is nonpositive).
double symmetricDeterminant(const double *A, int s);
void solveSymmetric(const double *A, int s, const double *b, double *x);

// Reduced overlap data of one projected subset in the legacy convention
// ([eq:multi-element]): S = L^T B' L, w = L^T v', f = A/(2 kappa)^(3r/4).
struct ReducedSubset {
  std::vector<double> S; // s x s row-major (s = d - r)
  std::vector<double> w; // s
  double f{0.0};
};

ReducedSubset reduceSubset(const ProjectedSubset &p, int d, const double *L,
                           int r, double kappa);

// Scalar and linear elements of one subset between two reduced subsets:
// P = f_k f_l det(S_k + S_l)^(-3/2), linear = P w_k^T (S_k + S_l)^-1 w_l
// (zero when the spectator space is empty, b = A).
struct SubsetElement {
  double scalar{0.0};
  double linear{0.0};
};

SubsetElement reducedElement(const ReducedSubset &k, const ReducedSubset &l,
                             int spectatorDim, bool withLinear);

// Convenience: project and reduce one subset for a primitive, and the
// element between two primitives for subset `subset` of `frames`.
ReducedSubset reducePrimitive(const double *B, const double *v, int d,
                              const SubsetFrames &frames, int subset,
                              double kappa);
SubsetElement subsetElement(const double *Bk, const double *vk,
                            const double *Bl, const double *vl, int d,
                            const SubsetFrames &frames, int subset,
                            double kappa, bool withLinear);

// Independent check form ([eq:multi-element]): direct integration in the
// (U, L) frame with the block matrix
//   J_* = [[D_k + kappa I, 0, F_k], [0, D_l + kappa I, F_l],
//          [F_k^T, F_l^T, G_k + G_l]]
// gives P = [(2 kappa)^r / det J_*]^(3/2) and the linear contraction
// a_k^T J_*^-1 a_l with the embedded directions a = (v_U, 0, v_L).
SubsetElement directElement(const double *Bk, const double *vk,
                            const double *Bl, const double *vl, int d,
                            const SubsetFrames &frames, int subset,
                            double kappa, bool withLinear);

// Sum over all C(A,b) subsets of one term between two primitives
// (CG_FewBody [eq:multi-sep-force]).
SubsetElement multiElement(int particles, int bodyRank, double kappa,
                           const double *Bk, const double *vk, const double *Bl,
                           const double *vl, int d, bool withLinear);

} // namespace gausscode

#endif
