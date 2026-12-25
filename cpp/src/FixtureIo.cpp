// Shared fixture/basis I/O extracted from the cgv1 app (R227).
#include "gausscode/FixtureIo.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "gausscode/Cli.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Version.h"

namespace gausscode {

void writeFixtureFile(const std::string &outPath, const FixtureSpec &spec) {
  std::ofstream out(outPath, std::ios::binary);
  if (!out)
    throw std::runtime_error("cannot write " + outPath);
  out << ((spec.l1Basis || spec.writeV6)
              ? "# fewbody-cg basis fixture v6\n"
              : (spec.l2Basis ? "# fewbody-cg basis fixture v5\n"
                              : "# fewbody-cg basis fixture v4\n"))
      << "# gausscode " << codeVersion() << " commit " << codeCommit() << "\n";
  for (const std::string &comment : spec.comments)
    out << comment << "\n";
  out << "system " << spec.system << "\n"
      << "A " << spec.particles << "\n"
      << "channel " << spec.channel << "\n";
  if (!spec.sectorLine.empty())
    out << "sector " << spec.sectorLine << "\n";
  auto writeForce = [&](const char *key, const Interaction &f) {
    out << key << " " << f.kind << " " << formatDouble(f.rangeFm) << " "
        << formatDouble(f.strengthMev) << " " << formatDouble(f.spinMev)
        << "\n";
  };
  writeForce("force", spec.force);
  writeForce("kernel_force", spec.kernelForce);
  const std::optional<SeparablePairForce> &sepPair =
      spec.kernelForce.separablePair ? spec.kernelForce.separablePair
                                     : spec.force.separablePair;
  if (sepPair)
    out << "separable_pair " << formatDouble(sepPair->singletMev) << " "
        << formatDouble(sepPair->singletRangeFm) << " "
        << formatDouble(sepPair->tripletMev) << " "
        << formatDouble(sepPair->tripletRangeFm) << "\n";
  for (const ForceTerm &t : spec.terms)
    out << "term " << t.bodyRank << " " << formatDouble(t.kappa) << " "
        << formatDouble(t.strengthMev) << "\n";
  const PhysConst &pc = spec.physConst;
  out << "physconst hbarC=" << formatDouble(pc.hbarC)
      << " mN=" << formatDouble(pc.massN) << " mpi=" << formatDouble(pc.massPi)
      << " gA=" << formatDouble(pc.gA) << " fpi=" << formatDouble(pc.fpi)
      << " massP=" << formatDouble(pc.massP)
      << " r_proton=" << formatDouble(pc.protonChargeRadiusFm)
      << " r2_neutron=" << formatDouble(pc.neutronChargeRadiusSqFm2) << "\n"
      << "overlap_tolerance " << formatDouble(spec.overlapTolerance) << "\n"
      << "diagonal_floor " << formatDouble(spec.diagonalFloor) << "\n"
      << "traps";
  for (double t : spec.traps)
    out << " " << formatDouble(t);
  out << "\nlevels " << spec.levels << "\nshapes " << spec.basis.shapes << "\n";
  if (!spec.permWeights.empty()) {
    out << "perm_weights";
    for (double w : spec.permWeights)
      out << " " << formatDouble(w);
    out << "\n";
  }
  if (!spec.generator.empty()) {
    out << "generator " << spec.generator << "\n"
        << "generator_family " << spec.generatorFamily << "\n"
        << "generator_seed " << spec.generatorSeed << "\n"
        << "generator_requested " << spec.generatorRequested << "\n";
  }
  out << "basis_hash "
      << fixtureBasisHash(spec.basis, spec.l2Basis, spec.l1Basis) << "\n";
  out << "widths\n";
  const Basis &basis = spec.basis;
  const int d = basis.dim;
  for (int i = 0; i < basis.shapes; ++i) {
    for (int k = 0; k < d * d; ++k) {
      if (k)
        out << ' ';
      out << formatDouble(basis.widths[(size_t)i * d * d + k]);
    }
    out << "\n";
  }
  out << "directions\n";
  for (int i = 0; i < basis.shapes; ++i) {
    for (int k = 0; k < d; ++k) {
      if (k)
        out << ' ';
      out << formatDouble(basis.directions[(size_t)i * d + k]);
    }
    out << "\n";
  }
  if (spec.l2Basis) {
    const Basis &l2 = *spec.l2Basis;
    const int ld = l2.dim;
    out << "l2_shapes " << l2.shapes << "\nl2_widths\n";
    for (int i = 0; i < l2.shapes; ++i) {
      for (int k = 0; k < ld * ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l2.widths[(size_t)i * ld * ld + k]);
      }
      out << "\n";
    }
    out << "l2_directions\n";
    for (int i = 0; i < l2.shapes; ++i) {
      for (int k = 0; k < ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l2.directions[(size_t)i * ld + k]);
      }
      out << "\n";
    }
  }
  if (spec.l1Basis) {
    const Basis &l1 = *spec.l1Basis;
    const int ld = l1.dim;
    out << "l1_shapes " << l1.shapes << "\nl1_widths\n";
    for (int i = 0; i < l1.shapes; ++i) {
      for (int k = 0; k < ld * ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l1.widths[(size_t)i * ld * ld + k]);
      }
      out << "\n";
    }
    out << "l1_directions\n";
    for (int i = 0; i < l1.shapes; ++i) {
      for (int k = 0; k < ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l1.directions[(size_t)i * ld + k]);
      }
      out << "\n";
    }
  }
  if (spec.alphaBasis) {
    const Basis &alpha = *spec.alphaBasis;
    out << "alpha_shapes " << alpha.shapes << "\nalpha_widths\n";
    const int ad = alpha.dim;
    for (int i = 0; i < alpha.shapes; ++i) {
      for (int k = 0; k < ad * ad; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(alpha.widths[(size_t)i * ad * ad + k]);
      }
      out << "\n";
    }
    out << "alpha_directions\n";
    for (int i = 0; i < alpha.shapes; ++i) {
      for (int k = 0; k < ad; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(alpha.directions[(size_t)i * ad + k]);
      }
      out << "\n";
    }
  }
  out << "expected 0\n";
  if (!out)
    throw std::runtime_error("failed while writing " + outPath);
}

Basis headBasis(const Basis &src, int count) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  const int d = src.dim;
  const int n = std::min(count, src.shapes);
  out.shapes = n;
  out.widths.assign(src.widths.begin(), src.widths.begin() + (size_t)n * d * d);
  out.directions.assign(src.directions.begin(),
                        src.directions.begin() + (size_t)n * d);
  return out;
}

std::vector<double> geomGrid(double lo, double hi, int count) {
  std::vector<double> out((size_t)count);
  if (count == 1) {
    out[0] = lo;
    return out;
  }
  for (int k = 0; k < count; ++k)
    out[(size_t)k] = lo * std::pow(hi / lo, (double)k / (count - 1));
  return out;
}

void parseSeedFlag(const std::string &token, uint64_t &seed, bool &hasSeed) {
  size_t used = 0;
  try {
    seed = std::stoull(token, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("--seed expects an unsigned integer");
  }
  if (used != token.size())
    throw std::runtime_error("--seed expects an unsigned integer");
  hasSeed = true;
}

std::vector<double> readNumbersFile(const std::string &path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open " + path);
  std::vector<double> out;
  std::string line;
  while (std::getline(in, line)) {
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    std::istringstream ss(line);
    std::string token;
    while (ss >> token)
      out.push_back(parseDouble(token, path));
  }
  if (out.empty())
    throw std::runtime_error(path + ": no numbers found");
  return out;
}

void checkWidthMatrix(const std::vector<double> &B, int d,
                      const std::string &path, int shape) {
  double maxAbs = 0.0;
  for (double x : B) {
    if (!std::isfinite(x))
      throw std::runtime_error(path + ": non-finite width entry (shape " +
                               std::to_string(shape) + ")");
    maxAbs = std::max(maxAbs, std::fabs(x));
  }
  for (int i = 0; i < d; ++i)
    for (int j = i + 1; j < d; ++j)
      if (std::fabs(B[(size_t)i * d + j] - B[(size_t)j * d + i]) >
          1e-10 * std::max(1.0, maxAbs))
        throw std::runtime_error(path +
                                 ": width matrix is not symmetric (shape " +
                                 std::to_string(shape) + ")");
  std::vector<double> L((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) {
      double sum = B[(size_t)i * d + j];
      for (int k = 0; k < j; ++k)
        sum -= L[(size_t)i * d + k] * L[(size_t)j * d + k];
      if (i == j) {
        if (!(sum > 0.0))
          throw std::runtime_error(
              path + ": width matrix is not positive definite (shape " +
              std::to_string(shape) + ")");
        L[(size_t)i * d + j] = std::sqrt(sum);
      } else {
        L[(size_t)i * d + j] = sum / L[(size_t)j * d + j];
      }
    }
}

Basis basisFromWidthsFile(const std::string &path, int particlesOut) {
  const int d = particlesOut - 1;
  const std::vector<double> values = readNumbersFile(path);
  const size_t per = (size_t)d * d;
  if (values.size() % per != 0)
    throw std::runtime_error(path + ": width count is not a multiple of d*d");
  Basis basis;
  basis.particles = particlesOut;
  basis.dim = d;
  basis.shapes = (int)(values.size() / per);
  basis.widths = values;
  basis.directions.assign((size_t)basis.shapes * d, 0.0);
  for (int s = 0; s < basis.shapes; ++s) {
    const std::vector<double> B(values.begin() + (size_t)s * per,
                                values.begin() + (size_t)(s + 1) * per);
    checkWidthMatrix(B, d, path, s);
  }
  return basis;
}

void applyDirectionsFile(Basis &basis, const std::string &path) {
  const std::vector<double> values = readNumbersFile(path);
  if (values.size() != (size_t)basis.shapes * basis.dim)
    throw std::runtime_error(path + ": direction count must be shapes*dim");
  for (double v : values)
    if (!std::isfinite(v))
      throw std::runtime_error(path + ": non-finite direction entry");
  basis.directions = values;
}

} // namespace gausscode
