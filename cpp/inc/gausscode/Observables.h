#ifndef GAUSSCODE_OBSERVABLES_H
#define GAUSSCODE_OBSERVABLES_H

#include <cmath>
#include <stdexcept>

#include "PhysConst.h"

namespace gausscode {

// One-body charge rms radius of CG_FewBody [eq:charge]
// (observables.one_body_charge_radius). The nucleon sizes and the
// Darwin-Foldy term come from PhysConst.
//
// Units: fm. Adds proton finite size, (N/Z) * neutron <r_n^2> and the
// Darwin-Foldy term to the point-proton <r^2>; two-body currents and the
// spin-orbit radius term are not included. protons >= 1, neutrons >= 0, and
// the resulting mean-square radius must be finite and nonnegative.
inline double oneBodyChargeRadius(double pointProtonFm, int protons,
                                  int neutrons,
                                  const PhysConst &pc = PhysConst{}) {
  // Reject invalid inputs before taking sqrt; negative mean-square radii can
  // arise numerically for very small radii with large neutron corrections.
  if (!std::isfinite(pointProtonFm) || pointProtonFm < 0)
    throw std::invalid_argument(
        "The point-proton radius must be finite and nonnegative");
  if (protons < 1 || neutrons < 0)
    throw std::invalid_argument(
        "Use a positive proton count and a nonnegative neutron count");
  const double r2 =
      pointProtonFm * pointProtonFm +
      pc.protonChargeRadiusFm * pc.protonChargeRadiusFm +
      static_cast<double>(neutrons) / protons * pc.neutronChargeRadiusSqFm2 +
      pc.darwinFoldyFm2();
  if (r2 < 0)
    throw std::invalid_argument(
        "The one-body charge mean-square radius is negative");
  return std::sqrt(r2);
}

} // namespace gausscode

#endif
