#include "gausscode/Csv.h"

#include <charconv>
#include <cmath>
#include <stdexcept>

namespace gausscode {

std::string formatDouble(double value) {
  char buf[64];
  const auto res = std::to_chars(buf, buf + sizeof buf, value);
  if (res.ec != std::errc())
    throw std::runtime_error("number formatting failed");
  std::string s(buf, res.ptr);
  if (std::isfinite(value) && s.find_first_of(".eE") == std::string::npos)
    s += ".0";
  return s;
}

std::string csvHeader() {
  return "system,channel,h0_mev,index,shapes,rank,energy_mev,matter_radius_fm,"
         "alpha_energy_mev,relative_energy_mev,point_proton_radius_fm,"
         "charge_radius_fm,force,range_fm,strength_mev,spin_mev";
}

namespace {

std::string optionalDouble(const std::optional<double> &v) {
  return v ? formatDouble(*v) : std::string();
}

} // namespace

void writeLevels(std::ostream &stream, const std::vector<LevelRow> &levels,
                 const Interaction &force) {
  stream << csvHeader() << "\r\n";
  for (const auto &lv : levels) {
    stream << lv.system << ',' << lv.channel << ',' << formatDouble(lv.h0Mev)
           << ',' << lv.index << ',' << lv.shapes << ',' << lv.rank << ','
           << formatDouble(lv.energyMev) << ','
           << formatDouble(lv.matterRadiusFm) << ','
           << optionalDouble(lv.alphaEnergyMev) << ','
           << optionalDouble(lv.relativeEnergyMev) << ','
           << optionalDouble(lv.pointProtonRadiusFm) << ','
           << optionalDouble(lv.chargeRadiusFm) << ',' << force.kind << ','
           << formatDouble(force.rangeFm) << ','
           << formatDouble(force.strengthMev) << ','
           << formatDouble(force.spinMev) << "\r\n";
  }
}

} // namespace gausscode
