// ExportNN: export an fdv2/nn2b NN partial-wave table in the gausscode
// table format (P4a, plan sec. 13).
//
//   ExportNN <preset> <order> <Lambda_mesh_MeV> <n> <nTail> <outfile>
//            [key=value ... job overrides]
//   ExportNN --eval <preset> <order> <pp_MeV> <p_MeV> [key=value ...]
//
// The table is the Y-projected Hamiltonian kernel of Momentum.h and
// CG_FewBody [eq:nn2b-adapter]:
//   V_Y(p',p) [MeV fm^3] = (hbar c)^3 / m_N * V_nn2b(p'_MeV, p_MeV),
// p_fm = p_MeV / hbarC, weights w_fm = w_MeV / hbarC (glTailMesh on
// [0, Lambda_mesh] + tangent tail), raw and unweighted, no 2^(3/4) leg
// factor (it belongs to the gausscode primitives), regulator included
// per leg by the fdv2 preset.
// (fdv2's partial-wave kernels carry the LS-convention factor
// m_N/(2 pi)^3 relative to the <r|p> = e^{i p r} plane-wave kernel; the
// gausscode table uses <r|p> = (2 pi)^(-3/2) e^{i p r} and MeV fm^3, so
// the conversion is (hbar c)^3/m_N, CG_FewBody [eq:nn2b-adapter].)
//
// Channels (P4a-4): the default is {1S0, 3S1-3D1} (blocks 1S0, 3S1, SD,
// DS, D3D1, byte-compatible with the P4a tables). The job key
// `channels=<labels>` (e.g. "1S0 3S1 1P1 3P0 3P1 3P2 1D2 3D2 3D3") or
// `channels=@gen(<jmax>,<lmax>)` selects any fdv2 channels; coupled
// channels write their four component blocks with generic tokens
// `pw:<lp>,<l>,<s>,<j>,<t>` (bra l first), and the manifest gains a
// `channels` line with the fdv2 full labels.
//
// Built with the fdv2 compiler (libstdc++) against libnn2b.a; compiled
// as a standalone executable by the gausscode CMake build.
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include "gausscode/Hash.h"
#include "gausscode/Version.h"
#include "nn2b/inc/JobFile.h"
#include "nn2b/inc/MomentumMesh.h"
#include "nn2b/inc/PhysConst.h"
#include "nn2b/inc/PotProvider.h"

#ifndef GAUSSCODE_FDV2_COMMIT
#define GAUSSCODE_FDV2_COMMIT "unknown"
#endif
#ifndef GAUSSCODE_FDV2_HEADER_HASH
#define GAUSSCODE_FDV2_HEADER_HASH "unknown"
#endif

namespace {

// Shortest round-trip number formatting for the table text; integral finite
// values get ".0" like the other gausscode table writers.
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

// Trim whitespace around job-file keys/values in command-line overrides.
std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

// Build the fdv2 job: the potential becomes "potential", then each trailing
// key=value token is applied in order (last wins, matching fdv2 JobFile).
nn2b::JobFile makeJob(const std::string &preset, int argc, char **argv,
                      int first) {
  nn2b::JobFile job;
  job.set("potential", preset);
  for (int i = first; i < argc; ++i) {
    const char *eq = std::strchr(argv[i], '=');
    if (!eq)
      throw std::invalid_argument(std::string("override needs key=value: ") +
                                  argv[i]);
    job.set(trim(std::string(argv[i], eq - argv[i])),
            trim(std::string(eq + 1)));
  }
  return job;
}

// Selected channels: the default {1S0, 3S1-3D1} or the job's `channels`
// list (whitespace/comma separated wave labels, or @gen(jmax,lmax)).
std::vector<nn2b::TwoBodyChannel> resolveChannels(const nn2b::JobFile &job,
                                                  bool *isDefault) {
  const std::string spec = job.get("channels", "");
  std::vector<nn2b::TwoBodyChannel> out;
  if (spec.empty()) {
    *isDefault = true;
    out.push_back(nn2b::parseSingleChannel("1S0"));
    out.push_back(nn2b::parseSingleChannel("3S1"));
    return out;
  }
  *isDefault = false;
  auto addUnique = [&](const nn2b::TwoBodyChannel &ch) {
    for (const nn2b::TwoBodyChannel &prev : out)
      if (prev == ch)
        return;
    out.push_back(ch);
  };
  if (spec.rfind("@gen(", 0) == 0) {
    if (spec.back() != ')' || spec.size() < 8)
      throw std::invalid_argument("bad channels generator: " + spec);
    const std::string inner = spec.substr(5, spec.size() - 6);
    const size_t comma = inner.find(',');
    if (comma == std::string::npos)
      throw std::invalid_argument("channels=@gen(jmax,lmax) expected");
    const int jmax = std::atoi(inner.substr(0, comma).c_str());
    const int lmax = std::atoi(inner.substr(comma + 1).c_str());
    std::vector<nn2b::TwoBodyChannel> gen;
    nn2b::gen2NChannels(jmax, lmax, gen);
    for (const nn2b::TwoBodyChannel &ch : gen)
      addUnique(ch);
  } else {
    std::string labels = spec;
    for (char &c : labels)
      if (c == ',')
        c = ' ';
    std::istringstream ss(labels);
    std::string tok;
    while (ss >> tok)
      for (const nn2b::TwoBodyChannel &ch : nn2b::parseChannelList(tok))
        addUnique(ch);
  }
  if (out.empty())
    throw std::invalid_argument("channels list is empty");
  return out;
}

// Standard gausscode token for the named blocks, generic pw: token otherwise.
std::string blockToken(int lp, int l, int s, int j, int t) {
  if (lp == 0 && l == 0 && s == 0 && j == 0 && t == 1)
    return "1S0";
  if (lp == 0 && l == 0 && s == 1 && j == 1 && t == 0)
    return "3S1";
  if (lp == 0 && l == 2 && s == 1 && j == 1 && t == 0)
    return "SD";
  if (lp == 2 && l == 0 && s == 1 && j == 1 && t == 0)
    return "DS";
  if (lp == 2 && l == 2 && s == 1 && j == 1 && t == 0)
    return "D3D1";
  if (lp == 1 && l == 1 && s == 1 && j == 0 && t == 1)
    return "3P0";
  return "pw:" + std::to_string(lp) + "," + std::to_string(l) + "," +
         std::to_string(s) + "," + std::to_string(j) + "," + std::to_string(t);
}

// Converted Y-projected table blocks, row-major (bra momentum i, ket j).
struct ExportData {
  bool defaultChannels{false};
  std::vector<std::string> channelLabels; // fdv2 full labels
  std::vector<std::string> tokens;
  std::vector<std::vector<double>> blocks;
};

// Evaluate the converted table blocks on the mesh (momenta in MeV). Each
// channel's components are in fdv2 canonical order (smaller l first):
// V[a][b] = <l_a s j|V|l_b s j> = bra component a, ket component b; a
// coupled channel yields four blocks in the order (0,0), (0,1), (1,0),
// (1,1). CG_FewBody [eq:nn2b-adapter]: V_Y = (hbar c)^3/m_N * V_nn2b,
// with the regulator already included per leg by the fdv2 preset. No
// grid weights or 2^(3/4) leg factors are applied here; the leg factor
// belongs to the gausscode primitives and is applied by Momentum.cpp.
ExportData evaluate(const std::string &preset, int order,
                    const std::vector<double> &rho, int argc, char **argv,
                    int first, nn2b::PhysConst *pcOut, std::string *potName,
                    nn2b::PotPreset *paramsOut) {
  const nn2b::JobFile job = makeJob(preset, argc, argv, first);
  const nn2b::PotInstance inst = nn2b::resolvePot(job);
  const nn2b::PhysConst pc = nn2b::physConstFromJob(job, nn2b::PhysConst{});
  *pcOut = pc;
  *potName = inst.name;
  *paramsOut = inst.params;
  const double conv = std::pow(pc.hbarC, 3) / pc.massN;
  const int np = (int)rho.size();
  ExportData data;
  const std::vector<nn2b::TwoBodyChannel> channels =
      resolveChannels(job, &data.defaultChannels);
  for (const nn2b::TwoBodyChannel &ch : channels) {
    const auto pot = nn2b::makePot<double>(inst, pc, ch);
    const int nc = ch.nComponents();
    std::vector<std::vector<double>> mats((size_t)nc * nc);
    for (auto &m : mats)
      m.assign((size_t)np * np, 0.0);
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        double V[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
        pot->matrix(order, ch, rho[i], rho[j], V);
        for (int a = 0; a < nc; ++a)
          for (int b = 0; b < nc; ++b)
            mats[(size_t)a * nc + b][(size_t)i * np + j] = conv * V[a][b];
      }
    data.channelLabels.push_back(ch.fullLabel());
    for (int a = 0; a < nc; ++a)
      for (int b = 0; b < nc; ++b) {
        data.tokens.push_back(
            blockToken(ch.L(a), ch.L(b), ch.S(), ch.J(), ch.T()));
        data.blocks.push_back(std::move(mats[(size_t)a * nc + b]));
      }
  }
  return data;
}

// Canonical digest of the resolved potential parameters (all LEC maps,
// regulator power/cutoff/nz and channel rules), used for
// `parameters_sha256`.
std::string parameterDigest(const nn2b::PotPreset &p) {
  std::ostringstream os;
  os.precision(17);
  os << "name=" << p.name << ";family=" << p.family
     << ";regulator=" << p.regulator << ";power=" << p.gaussianPower
     << ";nz=" << p.nz << ";Lambda=" << p.Lambda
     << ";zeroUnlisted=" << (p.zeroUnlistedWaves ? 1 : 0);
  auto appendMap = [&](const char *tag,
                       const std::map<std::string, double> &m) {
    os << ";" << tag << "=";
    for (const auto &kv : m)
      os << kv.first << ':' << kv.second << ',';
  };
  appendMap("cLO", p.cLO);
  appendMap("cNlo", p.cNlo);
  appendMap("dNlo", p.dNlo);
  appendMap("sdNlo", p.sdNlo);
  appendMap("cN2lo", p.cN2lo);
  appendMap("dN2lo", p.dN2lo);
  appendMap("eN2lo", p.eN2lo);
  appendMap("sdN2lo", p.sdN2lo);
  appendMap("sdQ2N2lo", p.sdQ2N2lo);
  os << ";nloOPEWaves=";
  for (const std::string &w : p.nloOPEWaves)
    os << w << ',';
  return gausscode::sha256Hex(os.str());
}

// SHA-256 of the non-comment header lines except the hash lines; matches
// readNNTable's manifestDigest.
std::string manifestDigest(const std::vector<std::string> &lines) {
  std::string data;
  for (const std::string &line : lines) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key.empty() || key == "sha256" || key == "manifest_sha256")
      continue;
    data += line;
    data += "\n";
  }
  return gausscode::sha256Hex(data);
}

std::string quoteJobToken(const std::string &token) {
  if (token.find_first_of(" \t") == std::string::npos)
    return token;
  return "\"" + token + "\"";
}

// Emit one "block <token>" section: np lines of np shortest-round-trip
// numbers. The concatenated body is what the table SHA-256 covers.
void appendBlock(std::ostringstream &body, const char *token,
                 const std::vector<double> &block, int np) {
  body << "block " << token << "\n";
  for (int i = 0; i < np; ++i) {
    for (int j = 0; j < np; ++j) {
      if (j)
        body << ' ';
      body << formatNumber(block[(size_t)i * np + j]);
    }
    body << "\n";
  }
}

} // namespace

// CLI: either --eval prints the converted blocks at one pair of momenta
// (used by TestNNProducer's withheld interpolation check), or the table mode
// builds the gl_tail mesh, exports units/manifest and writes the text table.
int main(int argc, char **argv) {
  try {
    if (argc >= 2 && std::string(argv[1]) == "--eval") {
      if (argc < 6) {
        std::fprintf(stderr, "usage: ExportNN --eval <preset> <order> <pp_MeV> "
                             "<p_MeV> [key=value ...]\n");
        return 2;
      }
      const std::string preset = argv[2];
      const int order = std::atoi(argv[3]);
      const double pp = std::atof(argv[4]);
      const double p = std::atof(argv[5]);
      nn2b::PhysConst pc;
      std::string potName;
      nn2b::PotPreset params;
      // Two-point mesh returns the single off-diagonal entry [0][1] = fp(pp,p).
      const ExportData d = evaluate(preset, order, {pp, p}, argc, argv, 6, &pc,
                                    &potName, &params);
      std::printf("preset %s\n", potName.c_str());
      for (size_t k = 0; k < d.tokens.size(); ++k)
        std::printf("%s %.17g\n", d.tokens[k].c_str(), d.blocks[k][1]);
      return 0;
    }
    if (argc < 7) {
      std::fprintf(stderr,
                   "usage: ExportNN <preset> <order> <Lambda_mesh_MeV> <n> "
                   "<nTail> <outfile> [key=value ...]\n"
                   "       ExportNN --eval <preset> <order> <pp_MeV> <p_MeV> "
                   "[key=value ...]\n");
      return 2;
    }
    const std::string preset = argv[1];
    const int order = std::atoi(argv[2]);
    const double lambdaMesh = std::atof(argv[3]);
    const int n = std::atoi(argv[4]);
    const int nTail = std::atoi(argv[5]);
    const std::string outPath = argv[6];
    if (order < 0 || !(lambdaMesh > 0.0) || n < 1 || nTail < 1)
      throw std::invalid_argument("invalid order or mesh arguments");
    // Same mesh construction as the adapter: Gauss-Legendre on
    // [0, lambdaMesh] plus a tangent tail, both momenta and weights in MeV.
    std::vector<double> rho, wMeV;
    nn2b::glTailMesh(n, nTail, lambdaMesh, rho, wMeV);
    nn2b::PhysConst pc;
    std::string potName;
    nn2b::PotPreset params;
    const ExportData d =
        evaluate(preset, order, rho, argc, argv, 7, &pc, &potName, &params);
    const int np = (int)rho.size();
    const double hbarC = pc.hbarC;
    // Table units: p_fm = p_MeV/hbarC, w_fm = w_MeV/hbarC (weights integrate
    // dp, so they carry the same 1/hbarC factor).
    std::vector<double> pFm((size_t)np), wFm((size_t)np);
    for (int i = 0; i < np; ++i) {
      pFm[i] = rho[i] / hbarC;
      wFm[i] = wMeV[i] / hbarC;
    }
    std::ostringstream body;
    for (size_t k = 0; k < d.tokens.size(); ++k)
      appendBlock(body, d.tokens[k].c_str(), d.blocks[k], np);
    const std::string bodyText = body.str();
    // Provenance: fdv2 commit (with +dirty) and hash of sorted nn2b/inc/*.h
    // supplied by CMake; resolved regulator/cutoff/parameters and the
    // export job are recorded in the header. manifest_sha256 covers all
    // non-comment header lines except sha256/manifest_sha256.
    const std::string producer = std::string("fdv2@") + GAUSSCODE_FDV2_COMMIT +
                                 ";headers=" + GAUSSCODE_FDV2_HEADER_HASH;
    std::string jobLine = preset;
    for (int i = 7; i < argc; ++i) {
      const std::string token = argv[i];
      if (token.find_first_of("\r\n") != std::string::npos)
        throw std::invalid_argument("export override contains a newline");
      jobLine += " " + quoteJobToken(token);
    }
    std::vector<std::string> header;
    header.push_back("schema gausscode-nn-table v1");
    header.push_back("preset " + (potName.empty() ? preset : potName));
    header.push_back("order " + std::to_string(order));
    header.push_back("code_version " + gausscode::codeVersion());
    header.push_back("code_commit " + gausscode::codeCommit());
    header.push_back("producer " + producer);
    header.push_back("regulator " + params.regulator);
    header.push_back("gaussian_power " + std::to_string(params.gaussianPower));
    header.push_back("nz " + std::to_string(params.nz));
    header.push_back("lambda_reg " + formatNumber(params.Lambda));
    header.push_back("job " + jobLine);
    header.push_back("parameters_sha256 " + parameterDigest(params));
    header.push_back("physconst hbarC=" + formatNumber(pc.hbarC) +
                     " mN=" + formatNumber(pc.massN));
    header.push_back("mesh scheme=gl_tail n=" + std::to_string(np) +
                     " lambda=" + formatNumber(lambdaMesh));
    {
      std::string line = "channels";
      if (d.channelLabels.empty())
        line += " -";
      else
        for (const std::string &label : d.channelLabels)
          line += " " + label;
      header.push_back(line);
    }
    {
      std::string line = "p";
      for (int i = 0; i < np; ++i)
        line += " " + formatNumber(pFm[i]);
      header.push_back(line);
    }
    {
      std::string line = "w";
      for (int i = 0; i < np; ++i)
        line += " " + formatNumber(wFm[i]);
      header.push_back(line);
    }
    const std::string manifest = manifestDigest(header);
    std::ofstream out(outPath, std::ios::binary);
    if (!out)
      throw std::runtime_error("cannot write " + outPath);
    out << "# gausscode-nn-table v1 (exported by ExportNN from fdv2 nn2b)\n";
    for (const std::string &line : header)
      out << line << "\n";
    out << "sha256 " << gausscode::sha256Hex(bodyText) << "\n";
    out << "manifest_sha256 " << manifest << "\n";
    out << bodyText;
    if (!out)
      throw std::runtime_error("cannot write " + outPath);
    std::printf("wrote %s (%d nodes, order %d, preset %s)\n", outPath.c_str(),
                np, order, potName.c_str());
    return 0;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "ExportNN: %s\n", e.what());
    return 2;
  }
}
