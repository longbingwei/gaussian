// Human-readable table renderers (O47): deterministic fixed-width output
// for dense LevelRow and perturbative PerturbativeRow results.
#include "gausscode/TableOutput.h"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

namespace gausscode {
namespace {

// Six fixed decimals; -0.0 is normalized so the sign never shows up.
// Values too large for the fixed buffer fall back to shortest round-trip.
std::string fixed6(double value) {
  if (value == 0.0)
    value = 0.0;
  char buf[512];
  const int written = std::snprintf(buf, sizeof buf, "%.6f", value);
  if (written < 0 || written >= (int)sizeof buf)
    return formatDouble(value);
  return buf;
}

std::string optionalFixed6(const std::optional<double> &value) {
  return value ? fixed6(*value) : std::string("-");
}

std::string textOrDash(const std::string &text) {
  return text.empty() ? std::string("-") : text;
}

std::string shortHash(const std::string &sha) {
  if (sha.empty())
    return "-";
  if (sha.size() <= 12)
    return sha;
  return sha.substr(0, 12) + "..";
}

// Aligned columns separated by two spaces, no trailing padding. Text columns
// are left-aligned and numeric columns right-aligned (header included).
void renderTable(std::ostream &out, const std::vector<std::string> &headers,
                 const std::vector<std::vector<std::string>> &rows,
                 const std::vector<bool> &rightAlign) {
  const size_t ncols = headers.size();
  std::vector<size_t> widths(ncols, 0);
  for (size_t c = 0; c < ncols; ++c)
    widths[c] = headers[c].size();
  for (const auto &row : rows)
    for (size_t c = 0; c < ncols && c < row.size(); ++c)
      widths[c] = std::max(widths[c], row[c].size());
  auto printRow = [&](const std::vector<std::string> &cells) {
    for (size_t c = 0; c < ncols; ++c) {
      const std::string text = c < cells.size() ? cells[c] : std::string();
      const bool right = c < rightAlign.size() && rightAlign[c];
      const size_t pad = widths[c] > text.size() ? widths[c] - text.size() : 0;
      if (c)
        out << "  ";
      if (c + 1 == ncols) {
        if (right)
          out << std::string(pad, ' ');
        out << text;
      } else if (right) {
        out << std::string(pad, ' ') << text;
      } else {
        out << text << std::string(pad, ' ');
      }
    }
    out << "\n";
  };
  printRow(headers);
  for (const auto &row : rows)
    printRow(row);
}

} // namespace

void writeLevelTable(std::ostream &stream, const std::vector<LevelRow> &levels,
                     const Interaction &force) {
  bool hasAlpha = false, hasRelative = false;
  bool hasPointProton = false, hasCharge = false;
  for (const LevelRow &lv : levels) {
    hasAlpha = hasAlpha || lv.alphaEnergyMev.has_value();
    hasRelative = hasRelative || lv.relativeEnergyMev.has_value();
    hasPointProton = hasPointProton || lv.pointProtonRadiusFm.has_value();
    hasCharge = hasCharge || lv.chargeRadiusFm.has_value();
  }
  std::vector<std::string> headers = {"system",     "channel",         "h0_mev",
                                      "index",      "shapes",          "rank",
                                      "energy_mev", "matter_radius_fm"};
  std::vector<bool> right = {false, false, true, true, true, true, true, true};
  auto addOptional = [&](bool present, const char *name) {
    if (!present)
      return;
    headers.emplace_back(name);
    right.push_back(true);
  };
  addOptional(hasAlpha, "alpha_energy_mev");
  addOptional(hasRelative, "relative_energy_mev");
  addOptional(hasPointProton, "point_proton_radius_fm");
  addOptional(hasCharge, "charge_radius_fm");
  std::vector<std::vector<std::string>> rows;
  rows.reserve(levels.size());
  for (const LevelRow &lv : levels) {
    std::vector<std::string> row = {lv.system,
                                    lv.channel,
                                    fixed6(lv.h0Mev),
                                    std::to_string(lv.index),
                                    std::to_string(lv.shapes),
                                    std::to_string(lv.rank),
                                    fixed6(lv.energyMev),
                                    fixed6(lv.matterRadiusFm)};
    if (hasAlpha)
      row.push_back(optionalFixed6(lv.alphaEnergyMev));
    if (hasRelative)
      row.push_back(optionalFixed6(lv.relativeEnergyMev));
    if (hasPointProton)
      row.push_back(optionalFixed6(lv.pointProtonRadiusFm));
    if (hasCharge)
      row.push_back(optionalFixed6(lv.chargeRadiusFm));
    rows.push_back(std::move(row));
  }
  renderTable(stream, headers, rows, right);
  stream << "force: kind=" << force.kind
         << " range_fm=" << formatDouble(force.rangeFm)
         << " strength_mev=" << formatDouble(force.strengthMev)
         << " spin_mev=" << formatDouble(force.spinMev) << "\n";
}

void writePerturbativeTable(std::ostream &stream,
                            const std::vector<PerturbativeRow> &rows) {
  bool hasPointProton = false, hasCharge = false, hasResponseSvm = false;
  for (const PerturbativeRow &row : rows) {
    hasPointProton = hasPointProton || row.pointProtonRadiusFm.has_value();
    hasCharge = hasCharge || row.chargeRadiusFm.has_value();
    hasResponseSvm = hasResponseSvm || row.responseSvm != "off";
  }
  std::vector<std::string> headers = {
      "system", "channel",        "h0_mev",           "index",
      "shapes", "reference_rank", "total_rank",       "response_dimension",
      "e0_mev", "e1_mev",         "e2_direct_mev",    "e2_iter_mev",
      "e2_mev", "cumulative_mev", "matter_radius_fm", "delta_matter_radius_fm"};
  std::vector<bool> right = {false, false, true, true, true, true, true, true,
                             true,  true,  true, true, true, true, true, true};
  auto addOptional = [&](bool present, const char *name, bool numeric) {
    if (!present)
      return;
    headers.emplace_back(name);
    right.push_back(numeric);
  };
  addOptional(hasPointProton, "point_proton_radius_fm", true);
  addOptional(hasPointProton, "delta_point_proton_radius_fm", true);
  addOptional(hasCharge, "charge_radius_fm", true);
  addOptional(hasCharge, "delta_charge_radius_fm", true);
  addOptional(hasResponseSvm, "response_svm", false);
  addOptional(hasResponseSvm, "response_svm_kets", true);
  std::vector<std::vector<std::string>> cells;
  cells.reserve(rows.size());
  for (const PerturbativeRow &row : rows) {
    std::vector<std::string> line = {row.system,
                                     row.channel,
                                     fixed6(row.h0Mev),
                                     std::to_string(row.index),
                                     std::to_string(row.shapes),
                                     std::to_string(row.referenceRank),
                                     std::to_string(row.totalRank),
                                     std::to_string(row.responseDimension),
                                     fixed6(row.e0Mev),
                                     fixed6(row.e1Mev),
                                     fixed6(row.e2DirectMev),
                                     fixed6(row.e2IterMev),
                                     fixed6(row.e2Mev),
                                     fixed6(row.cumulativeMev),
                                     fixed6(row.matterRadiusFm),
                                     fixed6(row.deltaMatterRadiusFm)};
    if (hasPointProton) {
      line.push_back(optionalFixed6(row.pointProtonRadiusFm));
      line.push_back(optionalFixed6(row.deltaPointProtonRadiusFm));
    }
    if (hasCharge) {
      line.push_back(optionalFixed6(row.chargeRadiusFm));
      line.push_back(optionalFixed6(row.deltaChargeRadiusFm));
    }
    if (hasResponseSvm) {
      line.push_back(row.responseSvm);
      line.push_back(std::to_string(row.responseSvmKets));
    }
    cells.push_back(std::move(line));
  }
  renderTable(stream, headers, cells, right);
  if (rows.empty())
    return;
  // Provenance summary from the first row (runs share one provenance);
  // complete fields remain in the CSV record and --pt-report output.
  const PerturbativeRow &row = rows.front();
  if (!row.forceSet.empty()) {
    stream << "provenance: force_set=" << row.forceSet
           << " h0_model=" << textOrDash(row.h0Model)
           << " parameter_set=" << textOrDash(row.parameterSet)
           << " three_nf=" << textOrDash(row.threeNf)
           << " pair_h0=" << textOrDash(row.pairH0)
           << " pair_w1=" << textOrDash(row.pairW1) << "\n";
  } else {
    stream << "provenance: prescription=" << textOrDash(row.prescription)
           << " four_nf=" << textOrDash(row.fourNf) << "\n";
  }
  stream << "provenance: iteration=" << textOrDash(row.iteration)
         << " tensor_mode=" << textOrDash(row.tensorMode)
         << " pieces=" << textOrDash(row.pieces)
         << " h0_table=" << shortHash(row.h0TableSha256)
         << " w1_table=" << shortHash(row.w1TableSha256)
         << " w2_table=" << shortHash(row.w2TableSha256) << "\n";
  stream << "provenance: d_wave_probability=" << fixed6(row.dWaveProbability)
         << " has_w2=" << (row.hasW2 ? "true" : "false")
         << " w2_deferred_terms=" << row.w2DeferredTerms
         << " reference_blocks=" << row.referenceBlocks << "\n";
}

} // namespace gausscode
