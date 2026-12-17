#ifndef GAUSSCODE_OBSERVABLES_H
#define GAUSSCODE_OBSERVABLES_H

#include <cmath>
#include <stdexcept>

namespace gausscode {

// Constants of observables.py.
constexpr double kK = 41.4710733;      // hbar^2/m_N [MeV fm^2], [eq:H]
constexpr double kHbarC = 197.3269804; // [MeV fm]
constexpr double kProtonChargeRadiusFm = 0.84075;     // CODATA 2022
constexpr double kNeutronChargeRadiusSqFm2 = -0.1155; // PDG 2024
inline const double kDarwinFoldyFm2 =
    0.75 * (kHbarC / 938.27208943) * (kHbarC / 938.27208943);

// One-body charge rms radius of CG_FewBody [eq:charge]
// (observables.one_body_charge_radius).
inline double oneBodyChargeRadius(double pointProtonFm, int protons,
                                  int neutrons) {
  if (!std::isfinite(pointProtonFm) || pointProtonFm < 0)
    throw std::invalid_argument(
        "The point-proton radius must be finite and nonnegative");
  if (protons < 1 || neutrons < 0)
    throw std::invalid_argument(
        "Use a positive proton count and a nonnegative neutron count");
  const double r2 =
      pointProtonFm * pointProtonFm +
      kProtonChargeRadiusFm * kProtonChargeRadiusFm +
      static_cast<double>(neutrons) / protons * kNeutronChargeRadiusSqFm2 +
      kDarwinFoldyFm2;
  if (r2 < 0)
    throw std::invalid_argument(
        "The one-body charge mean-square radius is negative");
  return std::sqrt(r2);
}

} // namespace gausscode

#endif
