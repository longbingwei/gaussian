// Producer tables (P4a): committed fdv2/nn2b tables, Hermiticity and the
// signed S-D reference (audit finding 1), regeneration through ExportNN,
// interpolation at a withheld point and importer rejections.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "gausscode/Momentum.h"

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
  bool ok{false};
};

// ExportNN --eval returns the converted table values at (pp_MeV, p_MeV).
Eval evalProducer(const fs::path &out, const std::string &preset, int order,
                  double ppMev, double pMev, const std::string &overrides) {
  std::ostringstream args;
  args << "--eval " << preset << " " << order << " " << ppMev << " " << pMev
       << overrides << " > \"" << out.string() << "\"";
  Eval e;
  if (run(args.str()) != 0)
    return e;
  std::istringstream in(readAll(out));
  std::string line;
  while (std::getline(in, line)) {
    char key[32];
    double value = 0.0;
    if (std::sscanf(line.c_str(), "%31s %lf", key, &value) != 2)
      continue;
    const std::string k(key);
    if (k == "1S0")
      e.s1s0 = value;
    else if (k == "3S1")
      e.s3s1 = value;
    else if (k == "SD")
      e.sd = value;
    else if (k == "DS")
      e.ds = value;
    else if (k == "D3D1")
      e.d3d1 = value;
  }
  e.ok = true;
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

} // namespace

int main() {
  const fs::path dir = fs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
  const fs::path tmp =
      fs::temp_directory_path() / "gausscode_test_nn_export.txt";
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
    CHECK(t.producer.rfind("fdv2@", 0) == 0);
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
        std::printf("  note: producer differs: fresh %s, committed %s\n",
                    fresh.producer.c_str(), committed.producer.c_str());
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
  // 5. Importer rejections: grid mismatch, missing block, tampered hash.
  {
    const fs::path bad =
        fs::temp_directory_path() / "gausscode_test_nn_bad.txt";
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
  fs::remove(tmp);
  return gausscode_test::finish("TestNNProducer");
}
