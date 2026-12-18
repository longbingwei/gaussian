// Level CSV writer: same column order and CRLF line endings as the legacy
// Python CLI (cli.write_levels), so reference rows remain comparable.
#include "gausscode/Csv.h"

#include <charconv>
#include <cmath>
#include <stdexcept>

namespace gausscode {

// Shortest round-trip representation used by the CSV and the run record;
// integral finite values keep a trailing ".0" to match Python repr.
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

// Header used by both the legacy and native front-ends (16 columns).
std::string csvHeader() {
  return "system,channel,h0_mev,index,shapes,rank,energy_mev,matter_radius_fm,"
         "alpha_energy_mev,relative_energy_mev,point_proton_radius_fm,"
         "charge_radius_fm,force,range_fm,strength_mev,spin_mev";
}

namespace {

// Unset optional fields (e.g. radii on n-alpha rows) are written empty.
std::string optionalDouble(const std::optional<double> &v) {
  return v ? formatDouble(*v) : std::string();
}

} // namespace

// One header and one CRLF-terminated row per LevelRow; force parameters are
// repeated on every row so each file is self-contained.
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
