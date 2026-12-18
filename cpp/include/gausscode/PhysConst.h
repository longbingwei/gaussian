#ifndef GAUSSCODE_PHYSCONST_H
#define GAUSSCODE_PHYSCONST_H

#include <iosfwd>

namespace gausscode {

// Physical constants, single source of truth for the native solver. The
// five fdv2 constants match ../faddeev/fdv2/nn2b/inc/PhysConst.h
// (nn2b::kHbarC, kMassN, kMassPi, kGA, kFpi); massP, the proton charge
// radius and the neutron charge-radius square are gausscode-only inputs
// of the one-body charge radius (CODATA/PDG). PhysConst is passed
// explicitly to the solvers and basis consumers; there is no global set.
//
// Units: MeV and fm with hbar*c = hbarC [MeV fm]. K = hbarC^2/massN is
// hbar^2/m_N [MeV fm^2] of CG_FewBody [eq:H].
constexpr double kHbarC = 197.3269804;                // MeV fm, == nn2b::kHbarC
constexpr double kMassN = 939.0;                      // MeV, == nn2b::kMassN
constexpr double kMassPi = 138.03;                    // MeV, == nn2b::kMassPi
constexpr double kGA = 1.29;                          // == nn2b::kGA
constexpr double kFpi = 92.4;                         // MeV, == nn2b::kFpi
constexpr double kMassP = 938.27208943;               // MeV, proton (CODATA)
constexpr double kProtonChargeRadiusFm = 0.84075;     // CODATA 2022
constexpr double kNeutronChargeRadiusSqFm2 = -0.1155; // PDG 2024

struct PhysConst {
  double hbarC = kHbarC;
  double massN = kMassN;
  double massPi = kMassPi;
  double gA = kGA;
  double fpi = kFpi;
  double massP = kMassP;
  double protonChargeRadiusFm = kProtonChargeRadiusFm;
  double neutronChargeRadiusSqFm2 = kNeutronChargeRadiusSqFm2;

  // hbar^2/m_N in MeV fm^2 (CG_FewBody [eq:H]).
  double K() const { return hbarC * hbarC / massN; }
  // 0.75 (hbar/(m_P c))^2 in fm^2, the Dirac charge-radius term.
  double darwinFoldyFm2() const {
    return 0.75 * (hbarC / massP) * (hbarC / massP);
  }
  // Throws std::invalid_argument if any value is non-physical.
  void validate() const;
  // One-line provenance text without newline:
  // hbarC:v,mN:v,mpi:v,gA:v,fpi:v,massP:v,r_proton:v,r2_neutron:v.
  void dump(std::ostream &os) const;
};

} // namespace gausscode

#endif
