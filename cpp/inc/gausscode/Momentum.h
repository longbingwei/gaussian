#ifndef GAUSSCODE_MOMENTUM_H
#define GAUSSCODE_MOMENTUM_H

#include <string>
#include <vector>

#include "Basis.h"

namespace gausscode {

// Radial momentum grid: Gauss-Legendre on [0, lambda] plus the
// tangent-mapped tail rho = lambda + lambda tan(pi u / 2), the same
// construction as fdv2 nn2b's glTailMesh. p is in fm^-1 and w integrates
// dp: Int_0^inf dp f(p) ~= sum_i w_i f(p_i). The p^2 dp weight of the
// contraction is d_i = w_i p_i^2.
struct RadialGrid {
  std::vector<double> p, w;
  std::string scheme;
  double lambda{0.0};
};

RadialGrid glTailGrid(int n, int nTail, double lambda);

// Modified spherical Bessel i_l(x) and the scaled form
// s_l(x) = exp(-|x|) i_l(x) (no overflow for large |x|).
// i_l(-x) = (-1)^l i_l(x); i_0(0) = 1 and i_l(0) = 0 for l > 0.
double modifiedSphericalBessel(int l, double x);
double scaledModifiedSphericalBessel(int l, double x);

// Angular factor of a scalar pair transition density exp(c p'.p)
// projected on a diagonal pair partial wave l:
//   int dOmega' int dOmega Y_lm(p') Y_lm*(p) exp(c p'.p)
//     / (unit-normalized Y) = 4 pi i_l(c p' p),
// and l = 0 (Y_00 = 1/sqrt(4 pi)) gives the scalar density 4 pi i_0.
double angularFactor(int l, double c, double pp, double p);

// Scalar transition density of two primitives after eliminating the
// spectator momenta (P4a):
//   K(p',p) = norm exp(-a p'^2 - b p^2 + c p'.p)
// [eq:spectral-kernel], with k = sqrt(2) p the pair momentum conjugate
// to s = X^T n_ij (CG_FewBody [eq:partial-fourier], [eq:H]). The 2^(3/4)
// leg factor per transformed side is included. Bbra and Bket are the
// d x d width matrices in the same units; `normalized` selects
// normalized primitives (spin-local path) over the unnormalized SU(4)
// kernel convention. The partial-wave projected density on diagonal
// component l is norm exp(-a p'^2 - b p^2) * angularFactor(l, c, p', p)
// ([eq:spectral-angular]).
struct SpectralKernel {
  double norm{0.0};
  double a{0.0}; // coefficient of the bra p'^2
  double b{0.0}; // coefficient of the ket p^2
  double c{0.0}; // coefficient of p'.p
};

SpectralKernel pairSpectralKernel(const double *Bbra, const double *Bket,
                                  int dim, const double *frame,
                                  bool normalized);
SpectralKernel pairSpectralKernel(const double *Bbra, const double *Bket,
                                  int particles, int pair, bool normalized);

// Value norm exp(-a p'^2 - b p^2) * angularFactor(l, c, p', p), computed
// in scaled form (no overflow).
double spectralKernelValue(const SpectralKernel &k, int l, double pp, double p);

// Generic partial-wave block V_{l'l}(p', p) with bra pair l `lp`, ket pair l
// `l`, pair spin s, pair j and pair isospin t (P4a-4). Stored in
// NNTable::pw for channels beyond the named S/P members; row-major
// [i * np + j], MeV fm^3, same Y-projected convention as the named blocks.
struct PWBlock {
  int lp{0};
  int l{0};
  int s{0};
  int j{0};
  int t{0};
  std::vector<double> values;
};

// Momentum-space NN partial-wave table on a declared radial grid.
// Blocks are row-major [i * size() + j] = V(p'_i, p_j) in MeV fm^3, with
// p in fm^-1, in the Y-projected kernel convention:
//   V_{l'l}(p',p) = int dOmega' dOmega Y_{l'm'}(p') <p'|V|l m>(p) Y*_{lm}(p)
// (bra momentum first, real). The 1S0 block is l=0; 3S1-3D1 holds the
// coupled 2x2 blocks: 3S1 (l=0,l=0), SD (bra l=0, ket l=2), DS, 3D1 (l=2).
// Additional channels (1P1, 3P1, 3P2-3F2, 1D2, 3D2, 3D3-3G3, ...) live in
// `pw` and are looked up with findBlock (named members first).
// Units: p in fm^-1, V in MeV fm^3, the Y-projected Hamiltonian kernel
// of [eq:nn2b-adapter]. Text tables hold the already converted kernel
// (p and w in fm^-1/fm, V_Y = (2 pi)^3/m_N V_nn2b); ExportNN performs the
// conversion from fdv2 nn2b at producer time and readNNTable checks the
// manifest and body hash.
struct NNTable {
  std::vector<double> p, w; // fm^-1, dp weights
  std::vector<double> s1s0;
  std::vector<double> s3s1;
  std::vector<double> sd, ds, d3d1;
  std::vector<double> p30; // optional 3P0 control block (P4b)
  // Spin-independent (scalar) potentials: scalar[l] is the Y-projected
  // diagonal block for pair angular momentum l; a contraction sums
  // (2l+1) K^{(l)} scalar[l] over l (the m sum of a scalar kernel).
  std::vector<std::vector<double>> scalar;
  // Additional partial-wave blocks (channels beyond the named members).
  std::vector<PWBlock> pw;
  // Manifest channel labels of the producer export (optional, e.g.
  // "1S0 3S1-3D1 1P1 3P0 ...").
  std::string channels;
  // Provenance (P4a-2 importer; manufactured tables leave them empty and
  // writeNNTable fills neutral defaults). Header fields:
  //   preset, order, code_version, code_commit, producer, regulator,
  //   gaussian_power, nz, lambda_reg, job, parameters_sha256, physconst,
  //   mesh, channels, p/w, sha256 (block body), manifest_sha256 (all
  //   non-comment header lines except the two hash lines).
  std::string schema, preset, producer, regulator, sha256;
  std::string codeVersion, codeCommit;
  std::string job;              // export job/override specification
  std::string parametersSha256; // digest of the resolved parameter set
  std::string manifestSha256;
  int order{0};
  int gaussianPower{0};     // 0 = not applicable (manufactured / no regulator)
  int nz{0};                // potential quadrature parameter (0 = unrecorded)
  double lambdaRegMev{0.0}; // cutoff Lambda in MeV (0 = no regulator)
  double massN{939.0};
  double hbarC{197.3269804};
  int size() const { return (int)p.size(); }
  double at(const std::vector<double> &block, int i, int j) const {
    return block[(size_t)i * size() + j];
  }
  // Look up V_{lp,l}^{sjt}: named S/P members first, then `pw`. Returns
  // nullptr when the block is absent.
  const std::vector<double> *findBlock(int lp, int l, int s, int j,
                                       int t) const;
};

// Manufactured S-wave blocks on a grid (P4a-1 exit tests):
//  - separable: V(p',p) = g u_0(p') u_0(p) with
//    u_0(p) = sqrt(4 pi) (2/(pi Lambda^2))^(3/4) exp(-p^2/Lambda^2),
//    Lambda = 2/R (the pair form factor of [eq:separable-force]);
//  - local Gaussian: the Y-projected diagonal blocks of g e^{-r^2/R^2}:
//    scalar[l](p',p) = pref e^{-(p'-p)^2/Lambda^2} s_l(2 p'p/Lambda^2),
//    pref = g pi^{3/2} R^3/(2 pi^2), Lambda = 2/R, l = 0..lmax.
NNTable separableTable(const RadialGrid &grid, double gMev, double rangeFm);
NNTable localGaussianTable(const RadialGrid &grid, double gMev, double rangeFm,
                           int lmax = 12);

// Which channel block of an NNTable is contracted.
enum class NNBlock { S1S0, S3S1, SD, DS, D3D1 };

// SU(4) L=0 pair-operator matrix (n x n, MeV) of one block on a basis:
//   sum over stored ket entries w_p sum over pairs k
//     sum_{a,b} w_a p_a^2 w_b p_b^2 K(B_i, B_entry; pair k)(p_a,p_b)
//                V(p_a, p_b)
// with the same ket permutation lists, pair frames and valence-exchange
// reduction as the position-space pair kernel. Only S-S blocks (S1S0,
// S3S1) are supported in the L=0 SU(4) basis; D-wave blocks throw
// std::invalid_argument (P4b adds the D sector).
std::vector<double> momentumPairOperator(int particles, const Basis &basis,
                                         const NNTable &table, NNBlock block);

// Scalar-potential contraction (manufactured / spin-independent tests):
//   sum over l = 0..scalar.size()-1 of (2l+1) times the pair operator of
//   scalar[l] with angular component l (sum over magnetic m of the scalar
//   kernel). Reproduces the full position-space pair kernel when scalar[l]
//   holds all partial waves up to convergence.
std::vector<double> momentumScalarOperator(int particles, const Basis &basis,
                                           const NNTable &table);

// Text table I/O (schema "gausscode-nn-table v1"): header lines, mesh
// nodes p and weights w, `channels` manifest labels (`-` when none),
// sha256 of the block body and manifest_sha256 of the header lines, then
// `block <token>` sections (1S0, 3S1, SD, DS, D3D1, 3P0, scalar:<l>, and
// generic `pw:<lp>,<l>,<s>,<j>,<t>` blocks) of size x size numbers.
// readNNTable verifies the schema, required provenance fields, the
// manifest hash, the grid, the body hash and generic block quantum
// numbers; fdv2-produced tables additionally require cutoff/power/nz,
// job, channels and parameters_sha256.
void writeNNTable(const std::string &path, const NNTable &table);
NNTable readNNTable(const std::string &path);

// Bilinear interpolation of one table block at (pp, p) on the grid; throws
// std::out_of_range outside [p.front(), p.back()].
double interpolateTable(const NNTable &table, const std::vector<double> &block,
                        double pp, double p);

} // namespace gausscode

#endif
