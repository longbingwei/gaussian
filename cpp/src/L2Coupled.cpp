// P6d-3 (R61a): J-coupled L=2 partner-sector transforms for Stage B.
#include "gausscode/L2Coupled.h"

#include <cmath>
#include <stdexcept>

#include "gausscode/Angular.h"

namespace gausscode {

std::complex<double> l2HarmonicOverlap(int component, int m) {
  if (component < 0 || component > 4 || m < -2 || m > 2)
    throw std::invalid_argument("l2HarmonicOverlap: invalid component or m");
  const double s2 = std::sqrt(0.5);
  const std::complex<double> I(0.0, 1.0);
  // Rows c=0..4, columns m=-2,-1,0,1,2.
  static const std::complex<double> R[5][5] = {
      {0.0, 0.0, 1.0, 0.0, 0.0},
      {0.0, -s2, 0.0, s2, 0.0},
      {0.0, -I * s2, 0.0, -I * s2, 0.0},
      {s2, 0.0, 0.0, 0.0, s2},
      {I * s2, 0.0, 0.0, 0.0, -I * s2}};
  return R[component][m + 2];
}

std::complex<double> l2ComponentPhase(int component) {
  if (component < 0 || component > 4)
    throw std::invalid_argument("l2ComponentPhase: component must be 0..4");
  return (component == 2 || component == 4) ? std::complex<double>(0.0, 1.0)
                                            : std::complex<double>(1.0, 0.0);
}

std::vector<L2ProductChannel> l2ProductChannels(int particles, int twoSp) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument("l2ProductChannels: particles must be 2..4");
  if (twoSp < 0 || twoSp > particles || ((twoSp - particles) % 2) != 0)
    throw std::invalid_argument("l2ProductChannels: invalid partner spin");
  if (twoSp != particles)
    throw std::invalid_argument(
        "l2ProductChannels: J-coupled transforms require the maximal partner "
        "spin S'=A/2 (twoSp = particles)");
  std::vector<L2ProductChannel> out;
  for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2)
    for (int c = 0; c < 5; ++c)
      out.push_back({twoSp, twoMSp, c});
  return out;
}

std::vector<L2CoupledTransform> l2CoupledTransforms(int particles, int twoSp,
                                                    int twoMJ) {
  const std::vector<L2ProductChannel> channels =
      l2ProductChannels(particles, twoSp);
  if (std::abs(twoMJ) > twoSp + 4)
    throw std::invalid_argument("l2CoupledTransforms: invalid twoMJ");
  if (std::abs(twoMJ - twoSp) % 2 != 0)
    throw std::invalid_argument(
        "l2CoupledTransforms: twoMJ parity does not match twoSp");
  std::vector<L2CoupledTransform> out;
  const int twoJMin = std::abs(4 - twoSp);
  const int twoJMax = 4 + twoSp;
  for (int twoJ = twoJMin; twoJ <= twoJMax; twoJ += 2) {
    L2CoupledTransform t;
    t.twoSp = twoSp;
    t.twoJ = twoJ;
    t.twoMJ = twoMJ;
    t.channels = channels;
    const size_t n = channels.size();
    t.re.assign(n, 0.0);
    t.im.assign(n, 0.0);
    std::vector<std::complex<double>> u(n, std::complex<double>(0.0, 0.0));
    for (size_t idx = 0; idx < n; ++idx) {
      const int twoMSp = channels[idx].twoMSp;
      const int c = channels[idx].c;
      for (int m = -2; m <= 2; ++m) {
        if (2 * m + twoMSp != twoMJ)
          continue;
        const double cg = clebschGordan(4, twoSp, 2 * m, twoMSp, twoJ, twoMJ);
        if (cg == 0.0)
          continue;
        // <Z_c|Y_{2m}> = conj(R(c,m)).
        u[idx] += cg * std::conj(l2HarmonicOverlap(c, m));
      }
      t.re[idx] = u[idx].real();
      t.im[idx] = u[idx].imag();
    }
    out.push_back(std::move(t));
  }
  return out;
}

} // namespace gausscode
