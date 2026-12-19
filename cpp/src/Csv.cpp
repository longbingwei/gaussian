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

std::string perturbativeCsvHeader() {
  return "system,channel,h0_mev,index,shapes,reference_rank,total_rank,"
         "response_dimension,e0_mev,e1_mev,e2_direct_mev,e2_iter_mev,e2_mev,"
         "cumulative_mev,matter_radius_fm,delta_matter_radius_fm,"
         "point_proton_radius_fm,delta_point_proton_radius_fm,"
         "charge_radius_fm,delta_charge_radius_fm,has_w2,w2_deferred_terms,"
         "prescription,four_nf,iteration,response_svm,response_svm_kets";
}

void writePerturbativeLevels(std::ostream &stream,
                             const std::vector<PerturbativeRow> &rows) {
  stream << perturbativeCsvHeader() << "\r\n";
  for (const PerturbativeRow &row : rows) {
    stream << row.system << ',' << row.channel << ',' << formatDouble(row.h0Mev)
           << ',' << row.index << ',' << row.shapes << ',' << row.referenceRank
           << ',' << row.totalRank << ',' << row.responseDimension << ','
           << formatDouble(row.e0Mev) << ',' << formatDouble(row.e1Mev) << ','
           << formatDouble(row.e2DirectMev) << ','
           << formatDouble(row.e2IterMev) << ',' << formatDouble(row.e2Mev)
           << ',' << formatDouble(row.cumulativeMev) << ','
           << formatDouble(row.matterRadiusFm) << ','
           << formatDouble(row.deltaMatterRadiusFm) << ','
           << optionalDouble(row.pointProtonRadiusFm) << ','
           << optionalDouble(row.deltaPointProtonRadiusFm) << ','
           << optionalDouble(row.chargeRadiusFm) << ','
           << optionalDouble(row.deltaChargeRadiusFm) << ','
           << (row.hasW2 ? "true" : "false") << ',' << row.w2DeferredTerms
           << ',' << row.prescription << ',' << row.fourNf << ','
           << row.iteration << ',' << row.responseSvm << ','
           << row.responseSvmKets << "\r\n";
  }
}

} // namespace gausscode
