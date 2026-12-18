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
// per leg by the fdv2 preset. Blocks: 1S0 (l=0) and the 3S1-3D1 coupled
// 2x2 blocks 3S1 (S-S), SD (bra l=0, ket l=2), DS, D3D1.
// (fdv2's partial-wave kernels carry the LS-convention factor
// m_N/(2 pi)^3 relative to the <r|p> = e^{i p r} plane-wave kernel; the
// gausscode table uses <r|p> = (2 pi)^(-3/2) e^{i p r} and MeV fm^3, so
// the conversion is (hbar c)^3/m_N, CG_FewBody [eq:nn2b-adapter].)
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
#include <system_error>
#include <string>
#include <vector>

#include "gausscode/Hash.h"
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

// Build the fdv2 job: the preset becomes "potential", then each trailing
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

// Converted Y-projected table blocks, row-major (bra momentum i, ket j).
struct Blocks {
  int np{0};
  std::vector<double> s1s0, s3s1, sd, ds, d3d1;
};

// Evaluate the converted table blocks on the mesh (momenta in MeV). The
// fdv2 3S1-3D1 channel stores components (3S1, 3D1): V[0][0]=3S1 S-S,
// V[0][1]=S-D, V[1][0]=D-S, V[1][1]=D-D; 1S0 is the single l=0 component.
// CG_FewBody [eq:nn2b-adapter]: V_Y = (2 pi)^3/m_N * V_nn2b, with the
// regulator already included per leg by the fdv2 preset. No grid weights or
// 2^(3/4) leg factors are applied here; the leg factor belongs to the
// gausscode primitives and is applied by Momentum.cpp, not by ExportNN.
Blocks evaluate(const std::string &preset, int order,
                const std::vector<double> &rho, int argc, char **argv,
                int first, nn2b::PhysConst *pcOut, std::string *potName) {
  const nn2b::JobFile job = makeJob(preset, argc, argv, first);
  const nn2b::PotInstance inst = nn2b::resolvePot(job);
  const nn2b::PhysConst pc = nn2b::physConstFromJob(job, nn2b::PhysConst{});
  *pcOut = pc;
  *potName = inst.name;
  const nn2b::TwoBodyChannel ch1s0 = nn2b::parseChannelList("1S0").at(0);
  const nn2b::TwoBodyChannel ch3s1 = nn2b::parseChannelList("3S1").at(0);
  const auto pot1 = nn2b::makePot<double>(inst, pc, ch1s0);
  const auto pot3 = nn2b::makePot<double>(inst, pc, ch3s1);
  // Unit conversion at the adapter boundary (CG_FewBody [eq:nn2b-adapter]);
  // fdv2's LS-convention kernel has m_N/(2 pi)^3 relative to the
  // <r|p> = e^{i p r} plane-wave kernel and the gausscode table uses
  // <r|p> = (2 pi)^(-3/2) e^{i p r}: V_Y [MeV fm^3] = (hbar c)^3/m_N V.
  // Momenta passed to fdv2 stay in MeV and are converted to fm^-1 on output.
  const double conv = std::pow(pc.hbarC, 3) / pc.massN;
  const int np = (int)rho.size();
  Blocks b;
  b.np = np;
  for (auto *v : {&b.s1s0, &b.s3s1, &b.sd, &b.ds, &b.d3d1})
    v->assign((size_t)np * np, 0.0);
  for (int i = 0; i < np; ++i)
    for (int j = 0; j < np; ++j) {
      double V1[2][2], V3[2][2];
      pot1->matrix(order, ch1s0, rho[i], rho[j], V1);
      pot3->matrix(order, ch3s1, rho[i], rho[j], V3);
      b.s1s0[(size_t)i * np + j] = conv * V1[0][0];
      b.s3s1[(size_t)i * np + j] = conv * V3[0][0];
      b.sd[(size_t)i * np + j] = conv * V3[0][1];
      b.ds[(size_t)i * np + j] = conv * V3[1][0];
      b.d3d1[(size_t)i * np + j] = conv * V3[1][1];
    }
  return b;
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
      // Two-point mesh returns the single off-diagonal entry [0][1] = fp(pp,p).
      const Blocks b =
          evaluate(preset, order, {pp, p}, argc, argv, 6, &pc, &potName);
      std::printf("preset %s\n", potName.c_str());
      std::printf("1S0 %.17g\n", b.s1s0[1]);
      std::printf("3S1 %.17g\n", b.s3s1[1]);
      std::printf("SD %.17g\n", b.sd[1]);
      std::printf("DS %.17g\n", b.ds[1]);
      std::printf("D3D1 %.17g\n", b.d3d1[1]);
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
    const Blocks b = evaluate(preset, order, rho, argc, argv, 7, &pc, &potName);
    const int np = b.np;
    const double hbarC = pc.hbarC;
    // Table units: p_fm = p_MeV/hbarC, w_fm = w_MeV/hbarC (weights integrate
    // dp, so they carry the same 1/hbarC factor).
    std::vector<double> pFm((size_t)np), wFm((size_t)np);
    for (int i = 0; i < np; ++i) {
      pFm[i] = rho[i] / hbarC;
      wFm[i] = wMeV[i] / hbarC;
    }
    std::ostringstream body;
    appendBlock(body, "1S0", b.s1s0, np);
    appendBlock(body, "3S1", b.s3s1, np);
    appendBlock(body, "SD", b.sd, np);
    appendBlock(body, "DS", b.ds, np);
    appendBlock(body, "D3D1", b.d3d1, np);
    const std::string bodyText = body.str();
    // Provenance: fdv2 commit (with +dirty) and hash of sorted nn2b/inc/*.h
    // supplied by CMake; the job's regulator is recorded for the manifest.
    const std::string producer = std::string("fdv2@") + GAUSSCODE_FDV2_COMMIT +
                                 ";headers=" + GAUSSCODE_FDV2_HEADER_HASH;
    const std::string job =
        makeJob(preset, argc, argv, 7).get("regulator", "gaussian4");
    std::ofstream out(outPath, std::ios::binary);
    if (!out)
      throw std::runtime_error("cannot write " + outPath);
    out << "# gausscode-nn-table v1 (exported by ExportNN from fdv2 nn2b)\n";
    out << "schema gausscode-nn-table v1\n";
    out << "preset " << (potName.empty() ? preset : potName) << "\n";
    out << "order " << order << "\n";
    out << "producer " << producer << "\n";
    out << "regulator " << job << "\n";
    out << "physconst hbarC=" << formatNumber(pc.hbarC)
        << " mN=" << formatNumber(pc.massN) << "\n";
    out << "mesh scheme=gl_tail n=" << np
        << " lambda=" << formatNumber(lambdaMesh) << "\n";
    out << "p";
    for (int i = 0; i < np; ++i)
      out << " " << formatNumber(pFm[i]);
    out << "\nw";
    for (int i = 0; i < np; ++i)
      out << " " << formatNumber(wFm[i]);
    // Hash covers only the block body; readNNTable recomputes it after
    // parsing the header and rejects truncated or tampered bodies.
    out << "\nsha256 " << gausscode::sha256Hex(bodyText) << "\n";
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
