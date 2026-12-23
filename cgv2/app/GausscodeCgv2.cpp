// Thin cgv2 CLI (R179): Set 0/1/2 capabilities inquiry and perturbative
// runs through the cgv2 force-set reader/adapter. Library-only backend logic
// stays in cgv2; CSV/table/record reuse the existing gausscode helpers.
#include "cgv2/Capabilities.h"
#include "cgv2/ForceSet.h"
#include "cgv2/SectorAdapter.h"
#include "cgv2/StateExport.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Sector.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"

using namespace cgv2;
namespace gs = gausscode;

namespace {

void usage(std::ostream &os) {
  os << "usage: gausscode-cgv2 run --inventory FILE --basis FILE [options]\n"
        "       gausscode-cgv2 capabilities --inventory FILE [options]\n"
        "Options: --force-set 0|1|2, --no-w1-3nf, --no-w1-4nf,\n"
        "  --nn-table-w1 PATH, --term b,kappa,g (repeatable),\n"
        "  --term-w1 b,kappa,g (repeatable), --particles A,\n"
        "  --orbital-l 0|1 (A=5), --channel SD (A=5,6), --component N "
        "(A=5,6),\n"
        "  --two-mt M (A=3,4 run), --two-t T (capabilities), --sector L,twoS,\n"
        "  twoJ,twoT,parity (A=3,4), --stop-at H0|W1|W2, --trap H0,\n"
        "  --overlap-tolerance T, --format csv|table, --csv PATH,\n"
        "  --record PATH, --state PATH\n";
}

struct Options {
  std::string command;
  std::string inventory;
  std::string basis;
  std::optional<ForceSet> forceSet;
  bool noW1ThreeNf{false};
  bool noW1FourNf{false};
  std::optional<std::string> w1Table;
  std::vector<ManyBodyInput> h0Terms;
  std::vector<ManyBodyInput> w1Terms;
  std::optional<int> particles;
  int orbitalL{0};
  std::string channel;
  std::optional<int> component;
  std::optional<int> twoMT;
  std::optional<int> twoT;
  gs::PerturbationStop stopAt{gs::PerturbationStop::W2};
  bool stopAtSet{false};
  std::optional<double> trap;
  std::optional<double> overlapTolerance;
  std::string format{"csv"};
  std::optional<std::string> csvPath;
  std::optional<std::string> recordPath;
  std::optional<std::string> statePath;
};

int parseInt(const std::string &text, const std::string &what) {
  if (text.empty())
    throw std::runtime_error(what + " expects an integer");
  char *end = nullptr;
  const long value = std::strtol(text.c_str(), &end, 10);
  if (end != text.c_str() + text.size())
    throw std::runtime_error(what + " expects an integer: '" + text + "'");
  return (int)value;
}

double parseDouble(const std::string &text, const std::string &what) {
  if (text.empty())
    throw std::runtime_error(what + " expects a number");
  char *end = nullptr;
  const double value = std::strtod(text.c_str(), &end);
  if (end != text.c_str() + text.size() || !std::isfinite(value))
    throw std::runtime_error(what + " expects a finite number: '" + text + "'");
  return value;
}

ForceSet parseForceSet(const std::string &text, const std::string &what) {
  if (text == "0" || text == "set0")
    return ForceSet::Set0;
  if (text == "1" || text == "set1")
    return ForceSet::Set1;
  if (text == "2" || text == "set2")
    return ForceSet::Set2;
  throw std::runtime_error(what + " expects 0, 1 or 2");
}

ManyBodyInput parseTerm(const std::string &text, const std::string &what) {
  const size_t first = text.find(',');
  const size_t second = first == std::string::npos ? std::string::npos
                                                   : text.find(',', first + 1);
  if (first == std::string::npos || second == std::string::npos ||
      text.find(',', second + 1) != std::string::npos)
    throw std::runtime_error(what + " expects b,kappa,g");
  ManyBodyInput manyBodyTerm;
  manyBodyTerm.bodyRank = parseInt(text.substr(0, first), what);
  manyBodyTerm.kappaFm2 =
      parseDouble(text.substr(first + 1, second - first - 1), what);
  manyBodyTerm.strength = parseDouble(text.substr(second + 1), what);
  return manyBodyTerm;
}

gs::Sector parseSector(const std::string &text, int particles,
                       const std::string &what) {
  std::vector<std::string> parts;
  std::string current;
  std::istringstream in(text);
  while (std::getline(in, current, ','))
    parts.push_back(current);
  if (parts.size() != 5)
    throw std::runtime_error(what + " expects L,twoS,twoJ,twoT,parity");
  gs::Sector sector;
  sector.particles = particles;
  sector.L = parseInt(parts[0], what);
  sector.twoS = parseInt(parts[1], what);
  sector.twoJ = parseInt(parts[2], what);
  sector.twoT = parseInt(parts[3], what);
  sector.parity = parseInt(parts[4], what);
  gs::validateSector(sector);
  return sector;
}

std::string orNone(const std::string &value) {
  return value.empty() ? "none" : value;
}

} // namespace

int main(int argc, char **argv) {
  try {
    Options opt;
    // --sector is stored as text and parsed once --particles/--basis
    // determine A.
    std::optional<std::string> sectorText;
    {
      if (argc < 2) {
        usage(std::cerr);
        return 2;
      }
      opt.command = argv[1];
      if (opt.command == "-h" || opt.command == "--help") {
        usage(std::cout);
        return 0;
      }
      if (opt.command != "run" && opt.command != "capabilities")
        throw std::runtime_error("unknown command '" + opt.command +
                                 "' (use run or capabilities)");
    }
    for (int i = 2; i < argc; ++i) {
      std::string arg = argv[i];
      std::string inlineValue;
      bool hasInline = false;
      if (arg.rfind("--", 0) == 0) {
        const size_t eq = arg.find('=');
        if (eq != std::string::npos) {
          inlineValue = arg.substr(eq + 1);
          arg = arg.substr(0, eq);
          hasInline = true;
        }
      }
      auto value = [&]() -> std::string {
        if (hasInline)
          return inlineValue;
        if (i + 1 >= argc)
          throw std::runtime_error(arg + " needs a value");
        return argv[++i];
      };
      if (arg == "--sector") {
        sectorText = value();
      } else if (arg == "--inventory") {
        opt.inventory = value();
      } else if (arg == "--basis") {
        opt.basis = value();
      } else if (arg == "--force-set") {
        opt.forceSet = parseForceSet(value(), arg);
      } else if (arg == "--no-w1-3nf") {
        opt.noW1ThreeNf = true;
      } else if (arg == "--no-w1-4nf") {
        opt.noW1FourNf = true;
      } else if (arg == "--nn-table-w1") {
        opt.w1Table = value();
      } else if (arg == "--term") {
        opt.h0Terms.push_back(parseTerm(value(), arg));
      } else if (arg == "--term-w1") {
        opt.w1Terms.push_back(parseTerm(value(), arg));
      } else if (arg == "--particles") {
        opt.particles = parseInt(value(), arg);
      } else if (arg == "--orbital-l") {
        opt.orbitalL = parseInt(value(), arg);
      } else if (arg == "--channel") {
        opt.channel = value();
      } else if (arg == "--component") {
        opt.component = parseInt(value(), arg);
      } else if (arg == "--two-mt") {
        opt.twoMT = parseInt(value(), arg);
      } else if (arg == "--two-t") {
        opt.twoT = parseInt(value(), arg);
      } else if (arg == "--stop-at") {
        opt.stopAt = gs::parsePerturbationStop(value());
        opt.stopAtSet = true;
      } else if (arg == "--trap") {
        opt.trap = parseDouble(value(), arg);
      } else if (arg == "--overlap-tolerance") {
        opt.overlapTolerance = parseDouble(value(), arg);
      } else if (arg == "--format") {
        opt.format = value();
        if (opt.format != "csv" && opt.format != "table")
          throw std::runtime_error("--format expects csv or table");
      } else if (arg == "--csv") {
        opt.csvPath = value();
      } else if (arg == "--record") {
        opt.recordPath = value();
      } else if (arg == "--state") {
        opt.statePath = value();
      } else if (arg == "--help" || arg == "-h") {
        usage(std::cout);
        return 0;
      } else {
        throw std::runtime_error("unrecognized option '" + arg + "'");
      }
    }
    if (opt.inventory.empty())
      throw std::runtime_error("--inventory FILE is required");
    if (opt.command == "run" && opt.basis.empty())
      throw std::runtime_error("--basis FILE is required for run");

    ReadOptions read;
    read.expectedSet = opt.forceSet;
    read.disableW1ThreeNf = opt.noW1ThreeNf;
    read.disableW1FourNf = opt.noW1FourNf;
    read.w1TablePath = opt.w1Table;
    if (!opt.h0Terms.empty())
      read.h0ManyBodyOverride = opt.h0Terms;
    if (!opt.w1Terms.empty())
      read.w1ManyBodyOverride = opt.w1Terms;
    const ResolvedForceSet fs = readForceSetInventory(opt.inventory, read);

    std::optional<gs::Fixture> fx;
    if (!opt.basis.empty())
      fx = gs::readFixture(opt.basis);
    int particles = 0;
    if (fx)
      particles = fx->particles;
    if (opt.particles) {
      if (particles != 0 && particles != *opt.particles)
        throw std::runtime_error("--particles does not match the fixture");
      particles = *opt.particles;
    }
    if (particles < 2 || particles > 6)
      throw std::runtime_error(
          "--particles A (A=2..6) or --basis FILE is required");
    if (opt.statePath && opt.command != "run")
      throw std::runtime_error("--state is only valid with run");
    if (opt.statePath && !checkStateExportCapability().ok)
      throw std::runtime_error(checkStateExportCapability().message);
    if (opt.command == "run" && opt.twoT)
      throw std::runtime_error(
          "--two-t is only valid with capabilities (run takes twice-T from "
          "the fixture sector or --sector)");
    if (opt.stopAtSet && opt.command != "run")
      throw std::runtime_error("--stop-at is only valid with run");
    std::optional<gs::Sector> sector;
    if (sectorText)
      sector = parseSector(*sectorText, particles, "--sector");
    else if (fx && fx->hasSector) {
      sector = fx->sector;
      if (sector->particles == 0)
        sector->particles = particles;
    }

    QuantumContext ctx;
    ctx.particles = particles;
    ctx.orbitalL = opt.orbitalL;
    ctx.clusterChannel = opt.channel;
    ctx.twoMT = opt.twoMT;
    if (opt.component)
      ctx.clusterComponent = *opt.component;

    if (opt.command == "capabilities") {
      int twoT = 0;
      if (opt.twoT)
        twoT = *opt.twoT;
      else if (sector)
        twoT = sector->twoT;
      else if (particles == 3)
        twoT = 1; // A=3 ground-state sector T=1/2
      else if (particles == 4)
        twoT = 0; // A=4 T=0 ground state
      const CapabilityResult result =
          checkForceSetContext(fs, ctx, twoT, cgv1BackendCapabilities());
      const OrderingSummary ord = orderingSummary(fs);
      const OperatorCharacter oc = forceSetCharacter(fs);
      std::cout << "force_set: " << forceSetName(fs.set) << "\n";
      std::cout << "ordering: " << ord.str() << "\n";
      std::cout << "pair_h0: " << pairForceRecord(fs, Placement::H0) << "\n";
      std::cout << "pair_w1: " << pairForceRecord(fs, Placement::W1) << "\n";
      std::cout << "operator_character: rotation="
                << (oc.rotation == RotationalCharacter::Scalar ? "scalar"
                                                               : "non-scalar")
                << " parity="
                << (oc.parity == ParityCharacter::Even
                        ? "even"
                        : (oc.parity == ParityCharacter::Odd ? "odd" : "mixed"))
                << " isospin="
                << (oc.isospin == IsospinCharacter::Scalar ? "scalar"
                                                           : "tz-conserving")
                << "\n";
      std::cout << "context: " << quantumContextRecord(ctx) << "\n";
      std::cout << "capability: "
                << (result.ok ? std::string("ok") : result.message) << "\n";
      return result.ok ? 0 : 2;
    }

    if (!fx)
      throw std::runtime_error("--basis FILE is required for run");
    struct Case {
      int twoS;
      int twoT;
      std::string channel;
    };
    std::vector<Case> cases;
    if (particles == 2) {
      if (sector)
        throw std::runtime_error(
            "A=2 cgv2 runs use the 1S0/3S1 channels and do not take --sector");
      if (!opt.channel.empty())
        throw std::runtime_error("--channel is only valid for A=5,6");
      cases = {{0, 2, "1S0"}, {2, 0, "3S1"}};
    } else if (particles == 3 || particles == 4) {
      if (!sector)
        throw std::runtime_error(
            "A=3,4 cgv2 runs require a fixture sector or --sector");
      if (sector->L != 0)
        throw std::runtime_error(
            "cgv2 runs use the L=0 explicit reference sector");
      if (!opt.channel.empty())
        throw std::runtime_error("--channel is only valid for A=5,6");
      cases = {{sector->twoS, sector->twoT, gs::sectorLabel(*sector)}};
    } else {
      if (sectorText)
        throw std::runtime_error("A=5,6 use --component, not --sector");
      std::string label;
      if (particles == 5)
        label = opt.channel == "SD"
                    ? "A=5 cluster SD"
                    : (opt.orbitalL == 1 ? "A=5 cluster P" : "A=5 cluster S");
      else
        label = opt.channel == "SD" ? "A=6 cluster SD" : "A=6 cluster L=0";
      cases = {{0, 0, label}};
    }
    if (opt.statePath && cases.size() != 1)
      throw std::runtime_error(
          "--state requires a single-channel run (A=3..6)");
    const double trap =
        opt.trap ? *opt.trap : (fx->traps.empty() ? 0.0 : fx->traps[0]);
    const double tol =
        opt.overlapTolerance ? *opt.overlapTolerance : fx->overlapTolerance;
    const OrderingSummary ord = orderingSummary(fs);
    const TableProvenance tableProv = tableProvenance(fs, systemContext(ctx));
    std::vector<gs::PerturbativeRow> rows;
    std::optional<StateExportFile> stateFile;
    for (const Case &cc : cases) {
      gs::PerturbativeSectorSpec base;
      base.particles = particles;
      base.basis0 = fx->basis;
      base.basis2 = fx->hasL2Basis ? fx->l2Basis : fx->basis;
      base.force = fx->kernelForce;
      base.twoS = cc.twoS;
      base.twoT = cc.twoT;
      base.h0Mev = trap;
      base.overlapTolerance = tol;
      base.physConst = fx->physConst;
      base.stop = opt.stopAt;
      const gs::PerturbativeSectorSpec spec = adaptForceSet(fs, ctx, base);
      const gs::PerturbativeSystem system = gs::buildPerturbativeSystem(spec);
      const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(system);
      gs::PerturbativeRow row;
      row.system = fx->system.empty() ? "system" : fx->system;
      row.channel = cc.channel;
      row.h0Mev = trap;
      row.index = 0;
      row.shapes = fx->basis.shapes;
      row.referenceRank = system.referenceStates.rank;
      row.totalRank = system.space.dim;
      row.responseDimension = lv.responseDimension;
      row.e0Mev = lv.e0;
      row.e1Mev = lv.e1;
      row.e2DirectMev = lv.e2Direct;
      row.e2IterMev = lv.e2Iter;
      row.e2Mev = lv.e2;
      row.cumulativeMev = lv.cumulative;
      row.matterRadiusFm = lv.matterRadius.r;
      row.deltaMatterRadiusFm = lv.matterRadius.delta;
      if (lv.pointProtonRadius) {
        row.pointProtonRadiusFm = lv.pointProtonRadius->r;
        row.deltaPointProtonRadiusFm = lv.pointProtonRadius->delta;
      }
      if (lv.chargeRadius) {
        row.chargeRadiusFm = lv.chargeRadius->r;
        row.deltaChargeRadiusFm = lv.chargeRadius->delta;
      }
      row.hasW2 = lv.hasW2;
      row.w2DeferredTerms = lv.w2DeferredTerms;
      row.prescription = "";
      row.fourNf = ord.fourNf;
      row.iteration = ord.iteration;
      row.forceSet = ord.forceSet;
      row.h0Model = ord.h0Model;
      row.parameterSet = fs.parameterSet;
      row.threeNf = ord.threeNf;
      row.pairH0 = pairForceRecord(fs, Placement::H0);
      row.pairW1 = pairForceRecord(fs, Placement::W1);
      row.responseSvm = "off";
      row.responseSvmKets = 0;
      row.eH0Mev = lv.e0;
      row.eW1Mev = lv.e0 + lv.e1;
      row.eW2Mev = lv.cumulative;
      row.deltaW1Mev = lv.e1;
      row.deltaW2Mev = lv.e2;
      row.dWaveProbability = lv.dWaveProbability;
      row.tensorMode = system.tensorMode;
      row.pieces = tableProv.pieces;
      row.w1TableSha256 = tableProv.w1TableSha256;
      row.consumedBlocks = tableProv.consumedBlocks;
      row.ignoredBlocks = tableProv.ignoredBlocks;
      row.referenceBlocks = lv.referenceBlocks;
      if (opt.statePath) {
        // The reference map is tagged with its basis fingerprint (physical
        // widths B/R^2 for the explicit sectors, the fixture basis for the
        // cluster paths); select the matching basis for the export.
        const std::uint64_t mapHash = system.referenceStates.map.basisHash;
        gs::Basis exportBasis = fx->basis;
        bool matched = gs::basisFingerprint(exportBasis) == mapHash;
        if (!matched) {
          const double r2 = fx->kernelForce.rangeFm * fx->kernelForce.rangeFm;
          gs::Basis physical = fx->basis;
          for (double &width : physical.widths)
            width /= r2;
          if (gs::basisFingerprint(physical) == mapHash) {
            exportBasis = physical;
            matched = true;
          }
        }
        if (!matched)
          throw std::runtime_error(
              "state export: reference map basis hash does not match the "
              "fixture basis");
        // Stopping at H0 leaves no first-order state: export the reference
        // only (state file v2, no psi1).
        const gs::PerturbativeLevel *exportLevel =
            opt.stopAt == gs::PerturbationStop::H0 ? nullptr : &lv;
        StateExport ex =
            perturbativeReferenceExport(system, exportLevel, ctx.orbitalL);
        ex.basis = exportBasis;
        ex.context = ctx;
        if (particles == 3 || particles == 4) {
          // The exported coefficients are the explicit highest-weight
          // (M_S=S, M_T=T) reference map; context.twoMT is the observable
          // projection, not a different coefficient space (R178/R182).
          ex.twoS = sector->twoS;
          ex.twoT = sector->twoT;
          ex.twoJ = sector->twoJ;
          ex.parity = sector->parity;
          ex.permutationConvention = "explicit-sector";
          ex.spinIsospinConvention = "highest-weight";
        } else if (particles == 5) {
          ex.twoS = 1;
          ex.twoT = 1;
          // L=0: J = S = 1/2. L=1: the driver does not split the
          // degenerate J=1/2,3/2 P-wave partners; record the lowest J.
          ex.twoJ = std::abs(ex.twoS - 2 * ctx.orbitalL);
          ex.parity = (ctx.orbitalL & 1) ? -1 : 1;
          ex.permutationConvention = "cluster-internal";
          ex.spinIsospinConvention = "cluster";
          ex.clusterConvention = "Cluster.h";
        } else {
          const int component = ctx.clusterComponent.value_or(0);
          ex.twoS = component < 3 ? 2 : 0;
          ex.twoT = component < 3 ? 0 : 2;
          ex.twoJ = ex.twoS;
          ex.parity = (ctx.orbitalL & 1) ? -1 : 1;
          ex.permutationConvention = "cluster-internal";
          ex.spinIsospinConvention = "cluster";
          ex.clusterConvention = "Cluster.h";
        }
        ex.state.system = row.system;
        ex.state.channel = row.channel;
        stateFile = writeStateFile(*opt.statePath, ex);
      }
      rows.push_back(std::move(row));
    }
    std::ofstream file;
    if (opt.csvPath) {
      file.open(*opt.csvPath, std::ios::binary);
      if (!file)
        throw std::runtime_error("cannot write " + *opt.csvPath);
      gs::writePerturbativeLevels(file, rows);
    }
    if (opt.format == "table")
      gs::writePerturbativeTable(std::cout, rows);
    else if (!opt.csvPath)
      gs::writePerturbativeLevels(std::cout, rows);
    if (opt.recordPath) {
      std::ofstream record(*opt.recordPath);
      if (!record)
        throw std::runtime_error("cannot write " + *opt.recordPath);
      // Record format: one line `record: ...` of space-separated key=value
      // tokens (no whitespace inside values; ordering uses the compact form).
      record << "record: mode=cgv2 basis_sha256=" << gs::sha256File(opt.basis)
             << " basis_hash=" << (fx->basisHash.empty() ? "-" : fx->basisHash)
             << " inventory_sha256=" << gs::sha256File(opt.inventory)
             << " inventory_tables=" << inventoryTableManifest(fs)
             << " inventory_tables_sha256=" << inventoryTableHash(fs)
             << " traps=" << gs::formatDouble(trap) << " levels=1";
      if (sector)
        record << " sector=" << sector->L << ',' << sector->twoS << ','
               << sector->twoJ << ',' << sector->twoT << ',' << sector->parity;
      record << " overlap_tolerance=" << gs::formatDouble(tol)
             << " stop_at=" << gs::perturbationStopName(opt.stopAt)
             << " force_set=" << ord.forceSet << " h0_model=" << ord.h0Model
             << " parameter_set=" << fs.parameterSet
             << " iterated=" << ord.iterated << " w1=" << ord.w1
             << " w2=" << ord.w2 << " three_nf=" << ord.threeNf
             << " four_nf=" << orNone(ord.fourNf)
             << " pair_h0=" << pairForceRecord(fs, Placement::H0)
             << " pair_w1=" << pairForceRecord(fs, Placement::W1)
             << " iteration=" << ord.iteration << " ordering=" << ord.compact()
             << " context=" << quantumContextRecord(ctx);
      if (fs.w1Table) {
        record << " pieces=" << tableProv.pieces
               << " tensor_mode=" << rows.front().tensorMode
               << " d_wave_probability="
               << gs::formatDouble(rows.front().dWaveProbability)
               << " nn_tables=w1:" << tableProv.w1TableSha256
               << " w1_table_sha256=" << tableProv.w1TableSha256
               << " h0_table_sha256= consumed_blocks="
               << tableProv.consumedBlocks
               << " ignored_blocks=" << tableProv.ignoredBlocks;
      }
      record << " reference_blocks=" << rows.front().referenceBlocks
             << " physconst=";
      fx->physConst.dump(record);
      if (stateFile)
        record << " " << stateExportRecord(*stateFile);
      record << " status=ok code_version=" << gs::codeVersion()
             << " code_commit=" << gs::codeCommit() << "\n";
      record.flush();
      if (!record)
        throw std::runtime_error("write failed for " + *opt.recordPath);
    }
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "gausscode-cgv2: " << error.what() << "\n";
    return 2;
  }
}
