// Human-readable table renderers (O47): deterministic fixed-width output
// for dense LevelRow and perturbative PerturbativeRow results.
#include "gausscode/TableOutput.h"

#include <algorithm>
#include <cstdio>
#include <string>
#include <utility>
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
    hasPointProton = hasPointProton || row.pointProtonRadiusFm.has_value() ||
                     !row.radiiComputed;
    hasCharge =
        hasCharge || row.chargeRadiusFm.has_value() || !row.radiiComputed;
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
    std::vector<std::string> line = {
        row.system,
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
        row.radiiComputed ? fixed6(row.matterRadiusFm) : std::string("n/a"),
        row.radiiComputed ? fixed6(row.deltaMatterRadiusFm)
                          : std::string("n/a")};
    if (hasPointProton) {
      line.push_back(row.radiiComputed ? optionalFixed6(row.pointProtonRadiusFm)
                                       : std::string("n/a"));
      line.push_back(row.radiiComputed
                         ? optionalFixed6(row.deltaPointProtonRadiusFm)
                         : std::string("n/a"));
    }
    if (hasCharge) {
      line.push_back(row.radiiComputed ? optionalFixed6(row.chargeRadiusFm)
                                       : std::string("n/a"));
      line.push_back(row.radiiComputed ? optionalFixed6(row.deltaChargeRadiusFm)
                                       : std::string("n/a"));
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

namespace {

constexpr size_t kSummaryLabelWidth = 14;
constexpr size_t kSummaryValueWidth = 11;

std::string padRight(const std::string &text, size_t width) {
  if (text.size() >= width)
    return text;
  return text + std::string(width - text.size(), ' ');
}

std::string padLeft(const std::string &text, size_t width) {
  if (text.size() >= width)
    return text;
  return std::string(width - text.size(), ' ') + text;
}

// Summary values are formatted like fixed6, but a small negative value
// that rounds to zero is shown as 0.000000 rather than -0.000000. The
// wide table keeps its existing numeric formatting.
std::string summaryFixed6(double value) {
  const std::string text = fixed6(value);
  return text == "-0.000000" ? std::string("0.000000") : text;
}

void writeSummaryNumber(std::ostream &out, const std::string &label,
                        double value, const char *unit) {
  out << "  " << padRight(label, kSummaryLabelWidth) << " "
      << padLeft(summaryFixed6(value), kSummaryValueWidth) << " " << unit
      << "\n";
}

void writeSummaryText(std::ostream &out, const std::string &label,
                      const std::string &text) {
  out << "  " << padRight(label, kSummaryLabelWidth) << " " << text << "\n";
}

void writeSummaryContinuation(std::ostream &out, const std::string &text) {
  out << "  " << std::string(kSummaryLabelWidth + 1, ' ') << text << "\n";
}

std::string manyBodyKind(int bodyRank) {
  if (bodyRank == 3)
    return "3NF";
  if (bodyRank == 4)
    return "4NF";
  return std::to_string(bodyRank) + " body";
}

void writeSummaryManyBody(
    std::ostream &out, const std::vector<PerturbativeSummaryManyBody> &terms) {
  if (terms.empty())
    return;
  out << "many-body inventory:\n";
  for (const PerturbativeSummaryManyBody &term : terms) {
    out << "  " << term.placement << "  " << manyBodyKind(term.bodyRank) << "  "
        << textOrDash(term.label) << "  kappa=" << formatDouble(term.kappaFm2)
        << " fm^-2  g=" << formatDouble(term.strengthMev) << " MeV\n";
    if (!term.source.empty())
      out << "           source=" << term.source << "\n";
  }
}

using KeyValue = std::pair<std::string, std::string>;

bool splitFields(const std::string &text, char separator, char assign,
                 std::vector<KeyValue> &fields) {
  fields.clear();
  size_t start = 0;
  while (true) {
    const size_t end = text.find(separator, start);
    const std::string token = end == std::string::npos
                                  ? text.substr(start)
                                  : text.substr(start, end - start);
    if (token.empty())
      return false;
    const size_t eq = token.find(assign);
    if (eq == std::string::npos || eq == 0 || eq + 1 >= token.size())
      return false;
    fields.emplace_back(token.substr(0, eq), token.substr(eq + 1));
    if (end == std::string::npos)
      return true;
    start = end + 1;
  }
}

bool fieldValue(const std::vector<KeyValue> &fields, const std::string &key,
                std::string &value) {
  bool found = false;
  for (const KeyValue &field : fields) {
    if (field.first != key)
      continue;
    if (found)
      return false;
    value = field.second;
    found = true;
  }
  return found;
}

// Convert a pair-force record token into the UI-style display form while
// preserving the original numeric strings. Unknown/malformed input falls
// back to the raw record token.
std::string formatPairStrength(const std::string &text) {
  if (text.empty())
    return text;
  std::vector<KeyValue> fields;
  if (!splitFields(text, ',', ':', fields))
    return text;
  std::string common, singlet, triplet, range, rangeS, rangeT;
  const bool hasCommon = fieldValue(fields, "common", common);
  const bool hasSinglet = fieldValue(fields, "singlet", singlet);
  const bool hasTriplet = fieldValue(fields, "triplet", triplet);
  const bool hasRange = fieldValue(fields, "range", range);
  const bool hasRangeS = fieldValue(fields, "range_s", rangeS);
  const bool hasRangeT = fieldValue(fields, "range_t", rangeT);
  if (fields.size() == 2 && hasCommon && hasRange)
    return "g_s = g_t = " + common + " MeV, R = " + range + " fm";
  if (fields.size() == 3 && hasSinglet && hasTriplet && hasRange)
    return "g_s = " + singlet + " MeV, g_t = " + triplet +
           " MeV, R = " + range + " fm";
  if (fields.size() == 4 && hasSinglet && hasTriplet && hasRangeS && hasRangeT)
    return "g_s = " + singlet + " MeV, R_s = " + rangeS +
           " fm; g_t = " + triplet + " MeV, R_t = " + rangeT + " fm";
  return text;
}

bool parseObservableChannel(const std::string &text, std::string &a,
                            std::string &re) {
  std::vector<KeyValue> fields;
  if (!splitFields(text, ',', '=', fields) || fields.size() != 2)
    return false;
  return fieldValue(fields, "a", a) && fieldValue(fields, "re", re);
}

// Convert a pair_observables record token (`h0:common:a=...,re=...` or
// `h0:singlet:...;triplet:...`) to one line for a common pair or two
// channel lines for a Set-2 pair. Unknown input is shown verbatim.
std::vector<std::string> formatPairObservables(const std::string &text) {
  if (text.empty())
    return {};
  std::string body = text;
  if (body.rfind("h0:", 0) == 0)
    body = body.substr(3);
  if (body.rfind("common:", 0) == 0) {
    std::string a, re;
    if (parseObservableChannel(body.substr(7), a, re))
      return {"a = " + a + " fm, r_e = " + re + " fm"};
    return {text};
  }
  if (body.rfind("singlet:", 0) == 0) {
    const size_t sep = body.find(";triplet:");
    if (sep == std::string::npos)
      return {text};
    std::string singletA, singletRe, tripletA, tripletRe;
    if (!parseObservableChannel(body.substr(8, sep - 8), singletA, singletRe) ||
        !parseObservableChannel(body.substr(sep + 9), tripletA, tripletRe))
      return {text};
    return {"1S0 a = " + singletA + " fm, r_e = " + singletRe + " fm",
            "3S1 a = " + tripletA + " fm, r_e = " + tripletRe + " fm"};
  }
  return {text};
}

} // namespace

void writePerturbativeSummary(std::ostream &stream,
                              const std::vector<PerturbativeRow> &rows,
                              const PerturbativeSummaryContext &context) {
  if (rows.empty())
    return;
  const PerturbativeRow &first = rows.front();
  stream << "system: " << first.system << "\n";
  if (!first.forceSet.empty()) {
    stream << "force set: " << first.forceSet;
    std::string detail = first.h0Model;
    if (!first.parameterSet.empty()) {
      if (!detail.empty())
        detail += ", ";
      detail += first.parameterSet;
    }
    if (!detail.empty())
      stream << " (" << detail << ")";
    stream << "\n";
  } else if (!first.prescription.empty()) {
    stream << "prescription: " << first.prescription << "\n";
    if (!first.fourNf.empty())
      stream << "four_nf: " << first.fourNf << "\n";
  }
  bool sameTrap = true;
  for (const PerturbativeRow &row : rows)
    if (row.h0Mev != first.h0Mev)
      sameTrap = false;
  if (sameTrap)
    stream << "trap hbar*omega0: " << formatDouble(first.h0Mev) << " MeV\n";
  if (!context.stopLevel.empty())
    stream << "stop level: " << context.stopLevel << "\n";
  writeSummaryManyBody(stream, context.manyBody);
  const std::vector<std::string> observables =
      formatPairObservables(context.pairObservables);
  for (const PerturbativeRow &row : rows) {
    stream << "\nchannel: " << row.channel << "\n";
    if (context.includeReferenceLevel) {
      std::string detail = "index=" + std::to_string(row.index) +
                           " reference_level=" +
                           std::to_string(row.referenceLevel);
      detail += row.index == row.referenceLevel ? " (reference)"
                                                : " (H0-only)";
      writeSummaryText(stream, "level", detail);
    }
    if (!sameTrap)
      stream << "  trap hbar*omega0: " << formatDouble(row.h0Mev) << " MeV\n";
    writeSummaryNumber(stream, "E0", row.e0Mev, "MeV");
    writeSummaryNumber(stream, "E1", row.e1Mev, "MeV");
    writeSummaryNumber(stream, "E2", row.e2Mev, "MeV");
    writeSummaryNumber(stream, "E_cumulative", row.cumulativeMev, "MeV");
    if (!row.radiiComputed) {
      writeSummaryText(stream, "r_m", "n/a");
      writeSummaryText(stream, "dr_m", "n/a");
      writeSummaryText(stream, "r_p", "n/a");
      writeSummaryText(stream, "dr_p", "n/a");
      writeSummaryText(stream, "r_ch", "n/a");
      writeSummaryText(stream, "dr_ch", "n/a");
    } else {
      writeSummaryNumber(stream, "r_m", row.matterRadiusFm, "fm");
      writeSummaryNumber(stream, "dr_m", row.deltaMatterRadiusFm, "fm");
      if (row.pointProtonRadiusFm) {
        writeSummaryNumber(stream, "r_p", *row.pointProtonRadiusFm, "fm");
        if (row.deltaPointProtonRadiusFm)
          writeSummaryNumber(stream, "dr_p", *row.deltaPointProtonRadiusFm,
                             "fm");
      }
      if (row.chargeRadiusFm) {
        writeSummaryNumber(stream, "r_ch", *row.chargeRadiusFm, "fm");
        if (row.deltaChargeRadiusFm)
          writeSummaryNumber(stream, "dr_ch", *row.deltaChargeRadiusFm, "fm");
      }
    }
    if (!row.pairH0.empty())
      writeSummaryText(stream, "pair H0", formatPairStrength(row.pairH0));
    if (!row.pairW1.empty())
      writeSummaryText(stream, "pair W1", formatPairStrength(row.pairW1));
    if (!observables.empty()) {
      writeSummaryText(stream, "H0 a/r_e", observables.front());
      for (size_t i = 1; i < observables.size(); ++i)
        writeSummaryContinuation(stream, observables[i]);
    }
    if (!row.responseSvm.empty() && row.responseSvm != "off")
      writeSummaryText(stream, "response SVM",
                       row.responseSvm + " (" +
                           std::to_string(row.responseSvmKets) + " kets)");
  }
  stream << "\n";
  if (!first.forceSet.empty()) {
    stream << "provenance: force_set=" << first.forceSet
           << " h0_model=" << textOrDash(first.h0Model) << "\n";
    stream << "provenance: parameter_set=" << textOrDash(first.parameterSet)
           << " three_nf=" << textOrDash(first.threeNf) << "\n";
    stream << "provenance: iteration=" << textOrDash(first.iteration)
           << " tensor_mode=" << textOrDash(first.tensorMode)
           << " has_w2=" << (first.hasW2 ? "true" : "false") << "\n";
  } else {
    stream << "provenance: prescription=" << textOrDash(first.prescription)
           << " four_nf=" << textOrDash(first.fourNf) << "\n";
    stream << "provenance: iteration=" << textOrDash(first.iteration)
           << " tensor_mode=" << textOrDash(first.tensorMode)
           << " has_w2=" << (first.hasW2 ? "true" : "false") << "\n";
  }
  if (!first.pieces.empty() || !first.h0TableSha256.empty() ||
      !first.w1TableSha256.empty() || !first.w2TableSha256.empty()) {
    stream << "provenance: pieces=" << textOrDash(first.pieces)
           << " h0_table=" << shortHash(first.h0TableSha256)
           << " w1_table=" << shortHash(first.w1TableSha256)
           << " w2_table=" << shortHash(first.w2TableSha256) << "\n";
  }
}

} // namespace gausscode
