#ifndef GAUSSCODE_CLUSTERSPIN_H
#define GAUSSCODE_CLUSTERSPIN_H

#include <vector>

#include "Basis.h"
#include "PhysConst.h"

namespace gausscode {

// Spin-dependent A=5,6 cluster matrices (O30 phase 1/2). Physical widths
// are fm^-2 (the SU(4) cluster convention); matrices are row-major with
// index component * shapes + shape, where the components are the explicit
// clusterInternalStates(A) (4 for A=5, 6 for A=6). The central and spin
// blocks are dimensionless V/g factors in the same unnormalized Gaussian
// convention as spatialMatrices; callers multiply by force.strengthMev and
// force.spinMev respectively.
struct ClusterSpinMatrices {
  int particles{0};
  int components{0};
  int shapes{0};
  std::vector<double> overlap;
  std::vector<double> kinetic;
  std::vector<double> rho;
  std::vector<double> central;
  std::vector<double> spin;
};

ClusterSpinMatrices
buildClusterSpinMatrices(int particles, const Basis &basis, double rangeFm,
                         const PhysConst &physConst = PhysConst{});

} // namespace gausscode

#endif
