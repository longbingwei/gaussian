#include "gausscode/PhysConst.h"

#include <charconv>
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace gausscode {

namespace {

// Shortest round-trip formatting (as formatDouble in Csv.h).
std::string formatNumber(double value) {
  char buf[64];
  const auto res = std::to_chars(buf, buf + sizeof buf, value);
  if (res.ec != std::errc())
    throw std::runtime_error("number formatting failed");
  std::string s(buf, res.ptr);
  if (std::isfinite(value) && s.find_first_of(".eE") == std::string::npos)
    s += ".0";
  return s;
}

void requirePositive(const char *name, double value) {
  if (!(std::isfinite(value) && value > 0.0))
    throw std::invalid_argument(std::string("PhysConst: non-physical ") + name +
                                " = " + formatNumber(value));
}

} // namespace

void PhysConst::validate() const {
  requirePositive("hbarC", hbarC);
  requirePositive("massN", massN);
  requirePositive("massPi", massPi);
  requirePositive("gA", gA);
  requirePositive("fpi", fpi);
  requirePositive("massP", massP);
  requirePositive("r_proton", protonChargeRadiusFm);
  if (!std::isfinite(neutronChargeRadiusSqFm2))
    throw std::invalid_argument("PhysConst: non-physical r2_neutron = " +
                                formatNumber(neutronChargeRadiusSqFm2));
}

void PhysConst::dump(std::ostream &os) const {
  os << "hbarC:" << formatNumber(hbarC) << ",mN:" << formatNumber(massN)
     << ",mpi:" << formatNumber(massPi) << ",gA:" << formatNumber(gA)
     << ",fpi:" << formatNumber(fpi) << ",massP:" << formatNumber(massP)
     << ",r_proton:" << formatNumber(protonChargeRadiusFm)
     << ",r2_neutron:" << formatNumber(neutronChargeRadiusSqFm2);
}

} // namespace gausscode
