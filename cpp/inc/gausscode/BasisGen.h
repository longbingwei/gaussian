#ifndef GAUSSCODE_BASISGEN_H
#define GAUSSCODE_BASISGEN_H
#include <cstdint>
#include <string>
#include <vector>
#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/PhysConst.h"
// P8 native basis generation (deterministic C++17; no Python dependency).
// The random streams use splitmix64 and Halton low-discrepancy points inside
// the documented seed/scale families. They are reproducible native streams,
// not bit-identical copies of NumPy/SciPy PCG64/Sobol; committed reference
// fixtures remain the control for the legacy rows. Generator provenance is
// recorded as `native-basisgen-v1`.
namespace gausscode {
// Variational spherical-Gaussian frequency hbar*omega in MeV (divide by K
// for the inverse squared width), exact for A=2-4 and the documented A=5
// configuration estimates of legacy/model.seed_frequency.
double seedFrequency(int particles, int ell, const Interaction &force,
                     const PhysConst &physConst = PhysConst{});
// Compact SU(4) family A=2..6: reference/isotropic widths, the eight
// prescribed pair deformations and deterministic pair-weight/compact
// samples. Like legacy compact_basis, prescribed seeds are always emitted
// even when `count` is smaller (the returned Basis.shapes is the actual
// emitted length); larger requests extend the sequence without changing
// earlier shapes.
Basis compactBasis(int particles, int count, uint64_t seed,
                   const Interaction &force,
                   const PhysConst &physConst = PhysConst{});
// Spin-local X/R trial family for A=3,4: reference, eight isotropic scales,
// 24 pair-deformed shapes and deterministic Halton/Sobol-like families;
// returns exactly `count` shapes (count >= 1). orbitalL=1/2 fills nonzero
// deterministic global directions for the linear/quadratic primitives
// (A=3,4 only); orbitalL=0 keeps the zero-direction L=0 convention.
Basis trialShapes(int particles, const Interaction &force, int count,
                  uint64_t seed, const PhysConst &physConst = PhysConst{},
                  int orbitalL = 0);

// P8a-3 trapped-channel native families:
//  - clusterBasis: A=5 products diag(B_alpha, h_j/K) with directions along
//    x_4 (legacy cluster_basis);
//  - clusterPairSources: one core-neutron pair projection of those products
//    (local width shift or separable spectator Schur complement);
//  - alphaSubset: greedy variational alpha shape selection for a fixed pool
//    over `hSamples` (full ground solve per candidate, deterministic);
//  - clusterCore: compact alpha pool (optionally appended trap widths) with
//    the alphaSubset selection;
//  - a6Basis: A=6 [42] family (trap oscillator seeds, alpha-core + two
//    relative-width cluster products and compact correlated shapes).
Basis clusterBasis(const Basis &alpha, const std::vector<double> &hGrid,
                   const PhysConst &physConst = PhysConst{});
Basis clusterPairSources(const Basis &alpha, const std::vector<double> &hGrid,
                         const Interaction &force,
                         const PhysConst &physConst = PhysConst{});
std::vector<int> alphaSubset(const Basis &pool, const Interaction &force,
                             int count, const std::vector<double> &hSamples,
                             double overlapTolerance,
                             const PhysConst &physConst = PhysConst{});
Basis clusterCore(const std::vector<double> &traps, const Interaction &force,
                  int alphaShapes, int coreShapes, double overlapTolerance,
                  bool includeTrapWidths,
                  const PhysConst &physConst = PhysConst{});
Basis a6Basis(const Basis &alphaCore, const std::vector<double> &traps,
              int relativeWidths, int compactShapes, uint64_t seed,
              const Interaction &force,
              const PhysConst &physConst = PhysConst{});
} // namespace gausscode
#endif
