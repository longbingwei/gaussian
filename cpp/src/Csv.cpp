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

// Minimal RFC-4180 field quoting for text columns that may contain commas
// (block lists such as 1S0,3S1,SD,DS,D3D1).
std::string csvText(const std::string &s) {
  if (s.find_first_of(",\"\r\n") == std::string::npos)
    return s;
  std::string out = "\"";
  for (char c : s) {
    if (c == '"')
      out += '"';
    out += c;
  }
  out += '"';
  return out;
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

std::string perturbativeCsvHeader(bool includeReferenceLevel) {
  std::string header =
      "system,channel,h0_mev,index,shapes,reference_rank,total_rank,"
      "response_dimension,e0_mev,e1_mev,e2_direct_mev,e2_iter_mev,e2_mev,"
      "cumulative_mev,matter_radius_fm,delta_matter_radius_fm,"
      "point_proton_radius_fm,delta_point_proton_radius_fm,"
      "charge_radius_fm,delta_charge_radius_fm,has_w2,w2_deferred_terms,"
      "prescription,four_nf,iteration,response_svm,response_svm_kets,"
      "e_h0_mev,e_w1_mev,e_w2_mev,delta_e_w1_mev,delta_e_w2_mev,"
      "d_wave_probability,tensor_mode,pieces,h0_table_sha256,"
      "w1_table_sha256,w2_table_sha256,consumed_blocks,ignored_blocks,"
      "reference_blocks,force_set,h0_model,parameter_set,three_nf,pair_h0,"
      "pair_w1";
  if (includeReferenceLevel)
    header += ",reference_level";
  return header;
}

void writePerturbativeLevels(std::ostream &stream,
                             const std::vector<PerturbativeRow> &rows,
                             bool includeReferenceLevel) {
  stream << perturbativeCsvHeader(includeReferenceLevel) << "\r\n";
  for (const PerturbativeRow &row : rows) {
    auto radius = [&](double value) {
      return row.radiiComputed ? formatDouble(value) : std::string("n/a");
    };
    auto optionalRadius = [&](const std::optional<double> &value) {
      return row.radiiComputed ? optionalDouble(value) : std::string("n/a");
    };
    stream << row.system << ',' << row.channel << ',' << formatDouble(row.h0Mev)
           << ',' << row.index << ',' << row.shapes << ',' << row.referenceRank
           << ',' << row.totalRank << ',' << row.responseDimension << ','
           << formatDouble(row.e0Mev) << ',' << formatDouble(row.e1Mev) << ','
           << formatDouble(row.e2DirectMev) << ','
           << formatDouble(row.e2IterMev) << ',' << formatDouble(row.e2Mev)
           << ',' << formatDouble(row.cumulativeMev) << ','
           << radius(row.matterRadiusFm) << ','
           << radius(row.deltaMatterRadiusFm) << ','
           << optionalRadius(row.pointProtonRadiusFm) << ','
           << optionalRadius(row.deltaPointProtonRadiusFm) << ','
           << optionalRadius(row.chargeRadiusFm) << ','
           << optionalRadius(row.deltaChargeRadiusFm) << ','
           << (row.hasW2 ? "true" : "false") << ',' << row.w2DeferredTerms
           << ',' << row.prescription << ',' << row.fourNf << ','
           << row.iteration << ',' << row.responseSvm << ','
           << row.responseSvmKets << ',' << formatDouble(row.eH0Mev) << ','
           << formatDouble(row.eW1Mev) << ',' << formatDouble(row.eW2Mev) << ','
           << formatDouble(row.deltaW1Mev) << ','
           << formatDouble(row.deltaW2Mev) << ','
           << formatDouble(row.dWaveProbability) << ','
           << csvText(row.tensorMode) << ',' << csvText(row.pieces) << ','
           << csvText(row.h0TableSha256) << ',' << csvText(row.w1TableSha256)
           << ',' << csvText(row.w2TableSha256) << ','
           << csvText(row.consumedBlocks) << ',' << csvText(row.ignoredBlocks)
           << ',' << row.referenceBlocks << ',' << row.forceSet << ','
           << row.h0Model << ',' << csvText(row.parameterSet) << ','
           << csvText(row.threeNf) << ',' << csvText(row.pairH0) << ','
           << csvText(row.pairW1);
    if (includeReferenceLevel)
      stream << ',' << row.referenceLevel;
    stream << "\r\n";
  }
}

} // namespace gausscode
