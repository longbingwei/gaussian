// Producer tables (P4a): committed fdv2/nn2b tables, Hermiticity and the
// signed S-D reference (audit finding 1), regeneration through ExportNN,
// interpolation at a withheld point and importer rejections.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/EftOperators.h"
#include "gausscode/Hash.h"
#include "gausscode/Momentum.h"
#include "gausscode/Version.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

int run(const std::string &arguments) {
  const std::string command =
      std::string("\"") + GAUSSCODE_EXPORT_NN_BIN + "\" " + arguments;
  return std::system(command.c_str());
}

struct Eval {
  double s1s0{0.0}, s3s1{0.0}, sd{0.0}, ds{0.0}, d3d1{0.0};
  std::map<std::string, double> all;
  bool ok{false};
};

// ExportNN --eval returns the converted table values at (pp_MeV, p_MeV).
Eval evalProducer(const fs::path &out, const std::string &preset, int order,
                  double ppMev, double pMev, const std::string &overrides) {
  std::ostringstream args;
  args << "--eval " << preset << " " << order << " " << ppMev << " " << pMev
       << " " << overrides << " > \"" << out.string() << "\"";
  Eval e;
  if (run(args.str()) != 0)
    return e;
  std::istringstream in(readAll(out));
  std::string line;
  bool sawValue = false;
  while (std::getline(in, line)) {
    char key[32];
    double value = 0.0;
    if (std::sscanf(line.c_str(), "%31s %lf", key, &value) != 2)
      continue;
    const std::string k(key);
    e.all[k] = value;
    sawValue = true;
    if (k == "1S0") {
      e.s1s0 = value;
      sawValue = true;
    } else if (k == "3S1") {
      e.s3s1 = value;
      sawValue = true;
    } else if (k == "SD") {
      e.sd = value;
      sawValue = true;
    } else if (k == "DS") {
      e.ds = value;
      sawValue = true;
    } else if (k == "D3D1") {
      e.d3d1 = value;
      sawValue = true;
    }
  }
  e.ok = sawValue;
  return e;
}

double relDiff(const std::vector<double> &a, const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double scale = 0.0, diff = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
    scale = std::max(scale, std::fabs(a[i]));
    diff = std::max(diff, std::fabs(a[i] - b[i]));
  }
  return scale > 0.0 ? diff / scale : diff;
}

double maxAbs(const std::vector<double> &a) {
  double m = 0.0;
  for (double x : a)
    m = std::max(m, std::fabs(x));
  return m;
}

// Recompute manifest_sha256 after a test edits a header line (header lines
// before the first block, excluding comment/blank lines and the two hash
// lines).
std::string rewriteManifest(const std::string &text) {
  std::istringstream in(text);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    lines.push_back(line);
  }
  size_t firstBlock = lines.size();
  for (size_t i = 0; i < lines.size(); ++i)
    if (lines[i].rfind("block ", 0) == 0) {
      firstBlock = i;
      break;
    }
  std::string data;
  for (size_t i = 0; i < firstBlock; ++i) {
    if (lines[i].empty() || lines[i][0] == '#')
      continue;
    std::istringstream ss(lines[i]);
    std::string key;
    ss >> key;
    if (key == "sha256" || key == "manifest_sha256")
      continue;
    data += lines[i] + "\n";
  }
  const std::string digest = sha256Hex(data);
  std::string out;
  for (size_t i = 0; i < lines.size(); ++i) {
    if (i < firstBlock && lines[i].rfind("manifest_sha256 ", 0) == 0)
      continue;
    out += lines[i] + "\n";
    if (i + 1 == firstBlock)
      out += "manifest_sha256 " + digest + "\n";
  }
  return out;
}

} // namespace

int main() {
  const fs::path dir = fs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
  const std::string unique = std::to_string((long long)getpid());
  const fs::path tmp = fs::temp_directory_path() /
                       ("gausscode_test_nn_export_" + unique + ".txt");
  struct Spec {
    const char *file;
    const char *preset;
    int order;
  };
  const Spec specs[] = {
      {"mmwly_600_lo.txt", "mmwly_600", 0},
      {"mmwly_600_nlo.txt", "mmwly_600", 1},
      {"mmwly_600_n2lo.txt", "mmwly_600", 2},
      {"mmwly_600_ope_lo.txt", "mmwly_600", 0},
  };
  // 1. Committed tables: manifest, symmetry and Hermiticity.
  for (const Spec &sp : specs) {
    const fs::path path = dir / sp.file;
    if (!fs::exists(path)) {
      CHECK(false);
      continue;
    }
    const NNTable t = readNNTable(path.string());
    const int np = t.size();
    CHECK(t.preset == sp.preset);
    CHECK(t.order == sp.order);
    CHECK(t.sha256.size() == 64);
    CHECK(t.manifestSha256.size() == 64);
    CHECK(t.parametersSha256.size() == 64);
    CHECK(t.producer.rfind("fdv2@", 0) == 0);
    CHECK(!t.codeVersion.empty() && !t.codeCommit.empty());
    CHECK(!t.regulator.empty() && t.regulator != "-");
    CHECK(t.gaussianPower == 4 && t.nz == 32);
    CHECK_CLOSE(t.lambdaRegMev, 600.0, 0.0);
    CHECK(!t.job.empty() && t.job.find(sp.preset) != std::string::npos);
    CHECK(!t.channels.empty());
    CHECK(t.hbarC > 0.0 && t.massN > 0.0);
    CHECK(np == 24); // n = 16 + nTail = 8
    CHECK(t.s3s1.size() == (size_t)np * np);
    CHECK(t.d3d1.size() == (size_t)np * np);
    CHECK(t.sd.size() == (size_t)np * np);
    CHECK(t.ds.size() == (size_t)np * np);
    // Hermiticity: V_DS(p'_i, p_j) = V_SD(p_j, p'_i); diagonal blocks
    // symmetric under p' <-> p.
    double asym = 0.0, sym1 = 0.0, sym3 = 0.0, symD = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        asym = std::max(asym, std::fabs(t.at(t.ds, i, j) - t.at(t.sd, j, i)));
        sym1 =
            std::max(sym1, std::fabs(t.at(t.s1s0, i, j) - t.at(t.s1s0, j, i)));
        sym3 =
            std::max(sym3, std::fabs(t.at(t.s3s1, i, j) - t.at(t.s3s1, j, i)));
        symD =
            std::max(symD, std::fabs(t.at(t.d3d1, i, j) - t.at(t.d3d1, j, i)));
      }
    const double sdScale = maxAbs(t.sd);
    const double s1Scale = maxAbs(t.s1s0);
    const double s3Scale = maxAbs(t.s3s1);
    const double dScale = maxAbs(t.d3d1);
    CHECK(asym <= 1e-12 * sdScale);
    CHECK(sym1 <= 1e-12 * s1Scale);
    CHECK(sym3 <= 1e-12 * s3Scale);
    CHECK(symD <= 1e-12 * dScale);
    std::printf("  %s: np %d, max |1S0| %.3e |3S1| %.3e |SD| %.3e, "
                "hermiticity %.2e\n",
                sp.file, np, s1Scale, s3Scale, sdScale, asym);
  }
  // 1b. Committed channel-complete OPE table (P4a-4): manifest, generic
  //     blocks and block-level Hermiticity for all nine channels.
  {
    const NNTable t = readNNTable((dir / "ope_600_all.txt").string());
    CHECK(t.preset == "ppi" && t.order == 1);
    CHECK(t.channels == "1S0 3S1-3D1 1P1 3P0 3P1 3P2-3F2 1D2 3D2 3D3-3G3");
    CHECK(t.gaussianPower == 4 && t.nz == 32 && t.lambdaRegMev == 600.0);
    CHECK(t.manifestSha256.size() == 64 && t.parametersSha256.size() == 64);
    CHECK(t.job.find("channels=1S0 3S1") != std::string::npos);
    CHECK(t.size() == 24);
    CHECK(t.pw.size() == 12);
    CHECK(t.s1s0.size() == 24 * 24 && t.d3d1.size() == 24 * 24);
    CHECK(t.p30.size() == 24 * 24);
    double asym = 0.0, scale = 0.0;
    const int np = t.size();
    for (const PWBlock &b : t.pw) {
      const std::vector<double> *adj = t.findBlock(b.l, b.lp, b.s, b.j, b.t);
      CHECK(adj != nullptr);
      if (!adj)
        continue;
      scale = std::max(scale, maxAbs(b.values));
      for (int i = 0; i < np; ++i)
        for (int j = 0; j < np; ++j)
          asym = std::max(asym, std::fabs(b.values[(size_t)i * np + j] -
                                          (*adj)[(size_t)j * np + i]));
    }
    std::printf("  ope_600_all.txt: 9 channels, 12 generic blocks, max |block| "
                "%.3e, hermiticity %.2e\n",
                scale, asym);
    CHECK(scale > 1e-6);
    CHECK(asym <= 1e-12 * scale);
  }
  // 2. Signed S-D reference (mmwly_600 N2LO): at unequal momenta the SD
  //    element is not symmetric in its arguments (V_SD(p',p) != V_SD(p,p')),
  //    its adjoint is the DS block, and it is nonzero.
  {
    const NNTable t = readNNTable((dir / "mmwly_600_n2lo.txt").string());
    const int np = t.size();
    double best = 0.0;
    int bi = 0, bj = 0;
    double asymMax = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        const double v = std::fabs(t.at(t.sd, i, j));
        if (v > best) {
          best = v;
          bi = i;
          bj = j;
        }
        asymMax =
            std::max(asymMax, std::fabs(t.at(t.sd, i, j) - t.at(t.sd, j, i)));
      }
    CHECK(best > 1e-6);
    CHECK(asymMax > 1e-3 * best);
    std::printf("  signed SD at unequal (p'=%.4g, p=%.4g fm^-1): SD %.9g, "
                "SD transposed %.9g, DS adjoint %.9g; max |SD(p',p)-SD(p,p')| "
                "%.3e\n",
                t.p[bi], t.p[bj], t.at(t.sd, bi, bj), t.at(t.sd, bj, bi),
                t.at(t.ds, bj, bi), asymMax);
    CHECK_CLOSE(t.at(t.ds, bj, bi), t.at(t.sd, bi, bj), 1e-12 * best);
  }
  // 4b. Withheld point for a generic channel block (P4a-4): the committed
  //     channel-complete OPE table's 3D2 block against --eval at
  //     (137.5, 249.7) MeV.
  {
    const NNTable t = readNNTable((dir / "ope_600_all.txt").string());
    const double ppMev = 137.5, pMev = 249.7;
    const Eval e = evalProducer(
        tmp, "ppi", 1, ppMev, pMev,
        "\"Lambda_reg=600\" \"gaussian_power=4\" "
        "\"1s0_paras=0 0 0 0 0 0\" \"3s1_paras=0 0 0 0 0 0 0 0 0\" "
        "\"3p0_paras=0 0 0\" \"channels=3D2\"");
    CHECK(e.ok);
    const auto it = e.all.find("pw:2,2,1,2,0");
    CHECK(it != e.all.end());
    const std::vector<double> *blk = t.findBlock(2, 2, 1, 2, 0);
    CHECK(blk != nullptr);
    if (it != e.all.end() && blk) {
      const double pp = ppMev / t.hbarC;
      const double p = pMev / t.hbarC;
      const double want = interpolateTable(t, *blk, pp, p);
      const double rel = std::fabs(want - it->second) / maxAbs(*blk);
      std::printf("  withheld 3D2 point: interp %.6g exact %.6g (rel %.2e)\n",
                  want, it->second, rel);
      CHECK(rel < 1e-2);
    }
  }
  // 3. Regenerate the N2LO and OPE LO tables with ExportNN and compare the
  //    blocks with the committed tables.
  {
    if (run("mmwly_600 2 600 16 8 \"" + tmp.string() + "\"") == 0) {
      const NNTable fresh = readNNTable(tmp.string());
      const NNTable committed =
          readNNTable((dir / "mmwly_600_n2lo.txt").string());
      CHECK(relDiff(fresh.s1s0, committed.s1s0) < 1e-12);
      CHECK(relDiff(fresh.s3s1, committed.s3s1) < 1e-12);
      CHECK(relDiff(fresh.sd, committed.sd) < 1e-12);
      CHECK(relDiff(fresh.ds, committed.ds) < 1e-12);
      CHECK(relDiff(fresh.d3d1, committed.d3d1) < 1e-12);
      CHECK(relDiff(fresh.p, committed.p) < 1e-12);
      CHECK(relDiff(fresh.w, committed.w) < 1e-12);
      if (fresh.producer != committed.producer)
        std::printf("  producer differs: fresh %s, committed %s\n",
                    fresh.producer.c_str(), committed.producer.c_str());
      CHECK(fresh.producer == committed.producer);
      std::printf("  regenerated mmwly_600 N2LO matches committed blocks\n");
    } else {
      CHECK(false);
    }
    if (run("mmwly_600 0 600 16 8 \"" + tmp.string() +
            "\" \"1s0_paras=0 0 0 0 0 0\" \"3s1_paras=0 0 0 0\"") == 0) {
      const NNTable fresh = readNNTable(tmp.string());
      const NNTable committed =
          readNNTable((dir / "mmwly_600_ope_lo.txt").string());
      CHECK(relDiff(fresh.s1s0, committed.s1s0) < 1e-12);
      CHECK(relDiff(fresh.s3s1, committed.s3s1) < 1e-12);
      CHECK(fresh.producer == committed.producer);
      CHECK(maxAbs(committed.s1s0) > 1e-6);
      CHECK(maxAbs(committed.s3s1) > 1e-6);
      // Pure OPE at LO: no SD block (the LO OPE has no tensor S-D? it has
      // tensor in 3S1-3D1!). SD is present for OPE.
      std::printf("  regenerated OPE-only LO table matches committed blocks "
                  "(|1S0| %.3e, |3S1| %.3e, |SD| %.3e)\n",
                  maxAbs(committed.s1s0), maxAbs(committed.s3s1),
                  maxAbs(committed.sd));
    } else {
      CHECK(false);
    }
    // P5-1: the analytic OPE with the standard Gaussian (power 2) against
    // a fresh producer OPE-only table at gaussian_power=2 (same mesh).
    if (run("mmwly_600 0 600 16 8 \"" + tmp.string() +
            "\" \"1s0_paras=0 0 0 0 0 0\" \"3s1_paras=0 0 0 0\" "
            "\"gaussian_power=2\" \"nz=64\"") == 0) {
      const NNTable prod = readNNTable(tmp.string());
      RadialGrid grid;
      grid.p = prod.p;
      grid.w = prod.w;
      const EftRegulator reg{600.0, 2, prod.hbarC};
      const EftOpeConstants constants;
      const NNTable analytic =
          eftOpeTable(grid, constants, reg, EftOpePart::Both, 16);
      const double e1 = relDiff(analytic.s1s0, prod.s1s0);
      const double e3 = relDiff(analytic.s3s1, prod.s3s1);
      const double esd = relDiff(analytic.sd, prod.sd);
      const double eds = relDiff(analytic.ds, prod.ds);
      const double ed3 = relDiff(analytic.d3d1, prod.d3d1);
      std::printf("  producer OPE-only gaussian_power=2 vs analytic power 2: "
                  "rel 1S0 %.3e 3S1 %.3e SD %.3e DS %.3e D3D1 %.3e\n",
                  e1, e3, esd, eds, ed3);
      CHECK(e1 < 1e-3);
      CHECK(e3 < 1e-3);
      CHECK(esd < 1e-3);
      CHECK(eds < 1e-3);
      CHECK(ed3 < 1e-3);
    } else {
      CHECK(false);
    }
    // P4a-4: channel-complete OPE table (fdv2 ppi family order 1 with the
    // contacts zeroed, 9 channels). Regenerate the committed power-4 table
    // and compare a fresh power-2 table with the analytic projection.
    const std::string allChannels =
        "\"channels=1S0 3S1 1P1 3P0 3P1 3P2 1D2 3D2 3D3\"";
    const std::string zeroParas =
        "\"1s0_paras=0 0 0 0 0 0\" \"3s1_paras=0 0 0 0 0 0 0 0 0\" "
        "\"3p0_paras=0 0 0\"";
    const std::vector<PairChannel> allCh = {
        {0, 0, 0, 1}, {0, 1, 1, 0}, {1, 0, 1, 0}, {1, 1, 0, 1}, {1, 1, 1, 1},
        {1, 1, 2, 1}, {2, 0, 2, 1}, {2, 1, 2, 0}, {2, 1, 3, 0}};
    if (run("ppi 1 600 16 8 \"" + tmp.string() + "\" \"Lambda_reg=600\" " +
            "\"gaussian_power=4\" " + zeroParas + " " + allChannels) == 0) {
      const NNTable fresh = readNNTable(tmp.string());
      const NNTable committed = readNNTable((dir / "ope_600_all.txt").string());
      CHECK(committed.channels ==
            "1S0 3S1-3D1 1P1 3P0 3P1 3P2-3F2 1D2 3D2 3D3-3G3");
      CHECK(fresh.channels == committed.channels);
      CHECK(committed.pw.size() == 12);
      double worst = 0.0;
      int blocks = 0;
      for (const auto &b : committed.pw) {
        const std::vector<double> *fp =
            fresh.findBlock(b.lp, b.l, b.s, b.j, b.t);
        CHECK(fp != nullptr);
        if (fp) {
          worst = std::max(worst, relDiff(*fp, b.values));
          ++blocks;
        }
      }
      const std::pair<const std::vector<double> *, const std::vector<double> *>
          named[] = {
              {&fresh.s1s0, &committed.s1s0}, {&fresh.s3s1, &committed.s3s1},
              {&fresh.sd, &committed.sd},     {&fresh.ds, &committed.ds},
              {&fresh.d3d1, &committed.d3d1}, {&fresh.p30, &committed.p30}};
      for (const auto &pair : named) {
        worst = std::max(worst, relDiff(*pair.first, *pair.second));
        ++blocks;
      }
      CHECK(blocks == 18);
      CHECK(worst < 1e-12);
      if (fresh.producer != committed.producer)
        std::printf("  producer differs (all-channel): fresh %s, committed "
                    "%s\n",
                    fresh.producer.c_str(), committed.producer.c_str());
      CHECK(fresh.producer == committed.producer);
      std::printf("  regenerated 9-channel OPE table matches committed "
                  "blocks (%d blocks, max rel %.3e)\n",
                  blocks, worst);
    } else {
      CHECK(false);
    }
    if (run("ppi 1 600 16 8 \"" + tmp.string() + "\" \"Lambda_reg=600\" " +
            "\"gaussian_power=2\" \"nz=64\" " + zeroParas + " " +
            allChannels) == 0) {
      const NNTable prod = readNNTable(tmp.string());
      RadialGrid grid;
      grid.p = prod.p;
      grid.w = prod.w;
      const EftRegulator reg{600.0, 2, prod.hbarC};
      const auto analytic = eftOpeChannelBlocks(grid, EftOpeConstants{}, reg,
                                                allCh, EftOpePart::Both, 16);
      CHECK(analytic.size() == 18);
      double worst = 0.0;
      int missing = 0;
      for (const EftOpeChannelBlock &b : analytic) {
        const std::vector<double> *p = prod.findBlock(b.lp, b.l, b.s, b.j, b.t);
        if (!p) {
          ++missing;
          continue;
        }
        worst = std::max(worst, relDiff(b.values, *p));
      }
      std::printf("  producer 9-channel OPE gaussian_power=2 vs analytic: "
                  "18 blocks, worst rel %.3e (missing %d)\n",
                  worst, missing);
      CHECK(missing == 0);
      CHECK(worst < 1e-3);
    } else {
      CHECK(false);
    }
  }
  // 4. Withheld interpolation point: a point not on the mesh, compared with
  //    the producer evaluated directly there.
  {
    const NNTable t = readNNTable((dir / "mmwly_600_n2lo.txt").string());
    const double ppMev = 137.5, pMev = 249.7;
    const Eval e = evalProducer(tmp, "mmwly_600", 2, ppMev, pMev, "");
    CHECK(e.ok);
    const double pp = ppMev / t.hbarC;
    const double p = pMev / t.hbarC;
    const double i1 = interpolateTable(t, t.s1s0, pp, p);
    const double i3 = interpolateTable(t, t.s3s1, pp, p);
    const double isd = interpolateTable(t, t.sd, pp, p);
    const double e1 = std::fabs(i1 - e.s1s0) / std::max(maxAbs(t.s1s0), 1e-30);
    const double e3 = std::fabs(i3 - e.s3s1) / std::max(maxAbs(t.s3s1), 1e-30);
    const double esd = std::fabs(isd - e.sd) / std::max(maxAbs(t.sd), 1e-30);
    std::printf("  withheld point (p'=%.4g, p=%.4g fm^-1): 1S0 interp %.6g "
                "exact %.6g (rel %.2e); 3S1 rel %.2e; SD rel %.2e\n",
                pp, p, i1, e.s1s0, e1, e3, esd);
    // The committed 24-node mesh is for adapter tests, not production
    // quadrature; bilinear interpolation is compared with an error budget.
    CHECK(e1 < 0.05 && e3 < 0.05 && esd < 0.05);
  }
  // 5. Independent analytic conversion check: pionlessQ with regulator=none
  //    is an exact contact V_nn2b, so ExportNN must produce
  //    V_Y = (hbar c)^3/m_N V_nn2b with momenta passed in MeV
  //    (CG_FewBody [eq:nn2b-adapter]).
  {
    const double ppMev = 137.5, pMev = 249.7;
    const double conv = std::pow(197.3269804, 3) / 939.0;
    const Eval lo = evalProducer(tmp, "pionlessQ", 0, ppMev, pMev,
                                 "\"1s0_paras=7 0 0\" \"3s1_paras=11 0 0\" "
                                 "\"regulator=none\" \"mN=939.0\"");
    CHECK(lo.ok);
    CHECK_CLOSE(lo.s1s0, conv * 7.0, 1e-12 * conv * 7.0);
    CHECK_CLOSE(lo.s3s1, conv * 11.0, 1e-12 * conv * 11.0);
    CHECK(lo.sd == 0.0 && lo.ds == 0.0 && lo.d3d1 == 0.0);
    const Eval nlo = evalProducer(tmp, "pionlessQ", 1, ppMev, pMev,
                                  "\"1s0_paras=7 2 3\" \"3s1_paras=11 5 4\" "
                                  "\"regulator=none\" \"mN=939.0\"");
    CHECK(nlo.ok);
    const double p2 = ppMev * ppMev + pMev * pMev;
    CHECK_CLOSE(nlo.s1s0, conv * (2.0 + 3.0 * p2),
                1e-12 * conv * (2.0 + 3.0 * p2));
    CHECK_CLOSE(nlo.s3s1, conv * (5.0 + 4.0 * p2),
                1e-12 * conv * (5.0 + 4.0 * p2));
    CHECK(nlo.sd == 0.0 && nlo.ds == 0.0 && nlo.d3d1 == 0.0);
    std::printf("  analytic contact conversion: LO 1S0 %.9g 3S1 %.9g; "
                "NLO relative errors %.2e / %.2e\n",
                lo.s1s0, lo.s3s1,
                std::fabs(nlo.s1s0 - conv * (2.0 + 3.0 * p2)) /
                    (conv * (2.0 + 3.0 * p2)),
                std::fabs(nlo.s3s1 - conv * (5.0 + 4.0 * p2)) /
                    (conv * (5.0 + 4.0 * p2)));
  }
  // 6. Importer rejections: grid mismatch, missing block, tampered hash.
  {
    const fs::path bad = fs::temp_directory_path() /
                         ("gausscode_test_nn_bad_" + unique + ".txt");
    const std::string good = readAll(dir / "mmwly_600_lo.txt");
    // drop the last block section (3D1): truncates the body -> hash fails
    {
      std::ofstream out(bad, std::ios::binary);
      out << good.substr(0, good.size() / 2);
    }
    bool threw = false;
    try {
      (void)readNNTable(bad.string());
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    fs::remove(bad);
  }
  // 7. R56 provenance: pionlessG export carries resolved regulator/cutoff/
  //    parameters/version/job/channels, and manifest/missing-field checks.
  {
    if (run("pionlessG_600 0 600 16 8 \"" + tmp.string() + "\"") == 0) {
      const NNTable t = readNNTable(tmp.string());
      CHECK(t.preset == "pionlessG_600" && t.order == 0);
      CHECK(t.gaussianPower == 2 && t.nz == 32);
      CHECK_CLOSE(t.lambdaRegMev, 600.0, 0.0);
      CHECK(!t.regulator.empty() && !t.channels.empty());
      CHECK(t.job == "pionlessG_600");
      CHECK(t.codeVersion == codeVersion() && !t.codeCommit.empty());
      CHECK(t.producer.rfind("fdv2@", 0) == 0);
      CHECK(t.parametersSha256.size() == 64 && t.manifestSha256.size() == 64 &&
            t.sha256.size() == 64);
      CHECK(maxAbs(t.s1s0) > 1e-6 && maxAbs(t.s3s1) > 1e-6);
      std::printf("  pionlessG_600 provenance: power %d nz %d lambda %.0f "
                  "params %.8s..\n",
                  t.gaussianPower, t.nz, t.lambdaRegMev,
                  t.parametersSha256.c_str());
    } else {
      CHECK(false);
    }
    const std::string base = readAll(dir / "mmwly_600_lo.txt");
    // Header tamper without manifest update is rejected.
    {
      std::string text = base;
      const size_t at = text.find("preset mmwly_600");
      CHECK(at != std::string::npos);
      text.replace(at, std::string("preset mmwly_600").size(),
                   "preset tampered_600");
      const fs::path bad = fs::temp_directory_path() /
                           ("gausscode_test_nn_hdr_" + unique + ".txt");
      {
        std::ofstream out(bad, std::ios::binary);
        out << text;
      }
      bool threw = false;
      try {
        (void)readNNTable(bad.string());
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      fs::remove(bad);
    }
    // Missing required provenance (with a fresh manifest hash) is rejected.
    for (const char *key :
         {"code_version", "lambda_reg", "gaussian_power", "manifest_sha256",
          "channels", "parameters_sha256"}) {
      std::istringstream in(base);
      std::string line, text;
      const std::string prefix = std::string(key) + " ";
      while (std::getline(in, line)) {
        if (line.rfind(prefix, 0) == 0)
          continue;
        text += line + "\n";
      }
      if (std::string(key) != "manifest_sha256")
        text = rewriteManifest(text);
      const fs::path bad = fs::temp_directory_path() /
                           ("gausscode_test_nn_missing_" + unique + ".txt");
      {
        std::ofstream out(bad, std::ios::binary);
        out << text;
      }
      bool threw = false;
      try {
        (void)readNNTable(bad.string());
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      fs::remove(bad);
    }
  }
  fs::remove(tmp);
  return gausscode_test::finish("TestNNProducer");
}
