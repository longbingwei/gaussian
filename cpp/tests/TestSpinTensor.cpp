// P5-3a spin rank-2 pair tensors and all-M spin-isospin spaces
// (CG_FewBody [eq:pair-tensor]): pair tensor identities, cross-sector
// blocks, Wigner-Eckart strength sum rules and all-M sector matrices.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include "gausscode/ExplicitSpin.h"
#include "gausscode/Orbital.h"
#include "gausscode/Sector.h"

using namespace gausscode;

namespace {

using Complex = std::complex<double>;
constexpr double kPi = 3.14159265358979323846264338327950288;

double maxAbsC(const std::vector<Complex> &a) {
  double m = 0.0;
  for (const Complex &v : a)
    m = std::max(m, std::abs(v));
  return m;
}

double maxAbsD(const std::vector<double> &a) {
  double m = 0.0;
  for (double v : a)
    m = std::max(m, std::fabs(v));
  return m;
}

// Row-major (n x m) times (m x p).
std::vector<Complex> matMul(const std::vector<Complex> &a,
                            const std::vector<Complex> &b, int n, int m,
                            int p) {
  std::vector<Complex> out((size_t)n * p, Complex(0.0, 0.0));
  for (int r = 0; r < n; ++r)
    for (int c = 0; c < p; ++c) {
      Complex sum(0.0, 0.0);
      for (int k = 0; k < m; ++k)
        sum += a[(size_t)r * m + k] * b[(size_t)k * p + c];
      out[(size_t)r * p + c] = sum;
    }
  return out;
}

// Complex conjugate transpose of a row-major (n x m) matrix -> (m x n).
std::vector<Complex> conjTranspose(const std::vector<Complex> &a, int n,
                                   int m) {
  std::vector<Complex> out((size_t)n * m);
  for (int r = 0; r < n; ++r)
    for (int c = 0; c < m; ++c)
      out[(size_t)c * n + r] = std::conj(a[(size_t)r * m + c]);
  return out;
}

double maxAbsDiffC(const std::vector<Complex> &a,
                   const std::vector<Complex> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t k = 0; k < std::min(a.size(), b.size()); ++k)
    d = std::max(d, std::abs(a[k] - b[k]));
  return d;
}

// SU(4)-singlet internal vector in the highest-weight (S,T) space: the range
// of the rank-1 antisymmetrized overlap of one isotropic scalar shape.
std::vector<double> singletInternal(int particles, int twoS, int twoT) {
  const int d = particles - 1;
  Basis iso;
  iso.particles = particles;
  iso.dim = d;
  iso.shapes = 1;
  iso.widths.assign((size_t)d * d, 0.0);
  for (int a = 0; a < d; ++a)
    iso.widths[(size_t)a * d + a] = 1.0;
  iso.directions.assign((size_t)d, 0.0);
  const ExplicitSectorMatrices m =
      buildExplicitSectorMatrices(particles, iso, twoS, twoT, 0);
  const int dim = m.internalDim;
  int col = 0;
  double best = -1.0;
  for (int c = 0; c < dim; ++c) {
    const double diag = std::fabs(m.overlap[(size_t)c * dim + c]);
    if (diag > best) {
      best = diag;
      col = c;
    }
  }
  std::vector<double> e((size_t)dim);
  double norm = 0.0;
  for (int r = 0; r < dim; ++r) {
    e[(size_t)r] = m.overlap[(size_t)r * dim + col];
    norm += e[(size_t)r] * e[(size_t)r];
  }
  norm = std::sqrt(norm);
  for (double &v : e)
    v /= norm;
  return e;
}

double relDiffD(const std::vector<double> &a, const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t k = 0; k < std::min(a.size(), b.size()); ++k)
    d = std::max(d, std::fabs(a[k] - b[k]));
  const double scale = std::max(maxAbsD(a), maxAbsD(b));
  return scale > 0.0 ? d / scale : d;
}

} // namespace

int main() {
  // 1. Spin-isospin spaces at arbitrary magnetic labels M_S, M_T.
  {
    struct Case {
      int A, twoS, twoT;
    };
    const Case cases[] = {{2, 0, 2}, {2, 2, 0}, {3, 1, 1}, {3, 3, 1},
                          {4, 0, 0}, {4, 2, 0}, {4, 4, 0}};
    for (const Case &cs : cases) {
      const SpinIsospinSpace top = spinIsospinSpace(cs.A, cs.twoS, cs.twoT);
      CHECK(top.twoMS == cs.twoS && top.twoMT == cs.twoT);
      int spaces = 0;
      for (int twoMS = -cs.twoS; twoMS <= cs.twoS; twoMS += 2)
        for (int twoMT = -cs.twoT; twoMT <= cs.twoT; twoMT += 2) {
          const SpinIsospinSpace sp =
              spinIsospinSpace(cs.A, cs.twoS, cs.twoT, twoMS, twoMT);
          CHECK(sp.twoMS == twoMS && sp.twoMT == twoMT);
          CHECK(sp.dim == top.dim);
          CHECK(sp.wordCount == top.wordCount);
          CHECK((int)sp.basis.size() == sp.dim);
          // Orthonormal word vectors.
          double orth = 0.0;
          for (int a = 0; a < sp.dim; ++a)
            for (int b = 0; b < sp.dim; ++b) {
              double d = 0.0;
              for (size_t w = 0; w < sp.basis[(size_t)a].size(); ++w)
                d += sp.basis[(size_t)a][w] * sp.basis[(size_t)b][w];
              orth = std::max(orth, std::fabs(d - (a == b ? 1.0 : 0.0)));
            }
          CHECK(orth < 1e-12);
          // Total S^2 and T^2 are diagonal in the arbitrary-M basis:
          // S^2 = 3A/4 I + 2 sum_k (P^{s=1}_k - 3/4 I), and analogously
          // for T^2; S_z/T_z have the fixed labels twoMS/twoMT.
          const int dim = sp.dim;
          const int npair = cs.A * (cs.A - 1) / 2;
          const double sVal = 0.25 * cs.twoS * (cs.twoS + 2);
          const double tVal = 0.25 * cs.twoT * (cs.twoT + 2);
          const double diagCoef = 0.75 * cs.A - 1.5 * npair;
          std::vector<double> S2((size_t)dim * dim, 0.0);
          std::vector<double> T2((size_t)dim * dim, 0.0);
          for (int r = 0; r < dim; ++r) {
            S2[(size_t)r * dim + r] = diagCoef;
            T2[(size_t)r * dim + r] = diagCoef;
          }
          for (int k = 0; k < npair; ++k) {
            for (int t = 0; t < 2; ++t) {
              const auto p = sp.pairProjector(k, 1, t);
              for (size_t z = 0; z < p.size(); ++z)
                S2[z] += 2.0 * p[z];
            }
            for (int s = 0; s < 2; ++s) {
              const auto p = sp.pairProjector(k, s, 1);
              for (size_t z = 0; z < p.size(); ++z)
                T2[z] += 2.0 * p[z];
            }
          }
          double eigErr = 0.0, zErr = 0.0;
          for (int r = 0; r < dim; ++r)
            for (int c = 0; c < dim; ++c) {
              eigErr = std::max(eigErr, std::fabs(S2[(size_t)r * dim + c] -
                                                  (r == c ? sVal : 0.0)));
              eigErr = std::max(eigErr, std::fabs(T2[(size_t)r * dim + c] -
                                                  (r == c ? tVal : 0.0)));
            }
          for (int col = 0; col < dim; ++col) {
            double sz = 0.0, tz = 0.0, norm2 = 0.0;
            for (int sw = 0; sw < sp.wordCount; ++sw)
              for (int iw = 0; iw < sp.wordCount; ++iw) {
                const double amp =
                    sp.basis[(size_t)col][(size_t)sw * sp.wordCount + iw];
                const double a2 = amp * amp;
                norm2 += a2;
                int sup = 0, iup = 0;
                for (int e = 0; e < cs.A; ++e) {
                  if (((sw >> e) & 1) == 0)
                    ++sup;
                  if (((iw >> e) & 1) == 0)
                    ++iup;
                }
                sz += a2 * (sup - (cs.A - sup)) * 0.5;
                tz += a2 * (iup - (cs.A - iup)) * 0.5;
              }
            zErr = std::max(zErr, std::fabs(sz / norm2 - 0.5 * twoMS));
            zErr = std::max(zErr, std::fabs(tz / norm2 - 0.5 * twoMT));
          }
          CHECK(eigErr < 1e-12);
          CHECK(zErr < 1e-12);
          ++spaces;
        }
      CHECK(spaces == (cs.twoS + 1) * (cs.twoT + 1));
    }
    auto throws = [](auto fn) {
      bool threw = false;
      try {
        fn();
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      return threw;
    };
    CHECK(throws([] { (void)spinIsospinSpace(3, 1, 1, 2, 1); })); // |M_S|>S
    CHECK(throws([] { (void)spinIsospinSpace(3, 1, 1, 1, 0); })); // parity
    CHECK(throws([] { (void)spinIsospinSpace(3, 1, 1, 0, 1); })); // parity
    std::printf("  all-M spaces: dims and orthonormality checked\n");
  }

  // 2. Pair spin rank-2 tensor identities (same-space): Hermiticity,
  //    Cartesian symmetry, pair scalar P^{s=1} - 3/4, singlet annihilation
  //    and the all-M sum rule sum_{M',c} ||S_c|psi>||^2 = (25/(32 pi))
  //    <P^{s=1}>.
  {
    const double triplet = 25.0 / (32.0 * kPi);
    struct Case {
      int A, twoS, twoT;
    };
    const Case cases[] = {{2, 2, 0}, {3, 1, 1}, {4, 0, 0}};
    for (const Case &cs : cases) {
      const SpinIsospinSpace sp = spinIsospinSpace(cs.A, cs.twoS, cs.twoT);
      const int dim = sp.dim;
      const int npair = cs.A * (cs.A - 1) / 2;
      double herm = 0.0, symm = 0.0, scalarErr = 0.0, sumErr = 0.0,
             singletErr = 0.0, scale = 0.0;
      for (int k = 0; k < npair; ++k) {
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b) {
            const std::vector<Complex> t = sp.pairSpinTensor(k, a, b);
            const std::vector<Complex> tb = sp.pairSpinTensor(k, b, a);
            const std::vector<Complex> th = conjTranspose(t, dim, dim);
            scale = std::max(scale, maxAbsC(t));
            symm = std::max(symm, maxAbsDiffC(t, tb));
            herm = std::max(herm, maxAbsDiffC(t, th));
          }
        // pair scalar = sum_a T^{aa} = P^{s=1} - 3/4.
        std::vector<Complex> scalar((size_t)dim * dim, Complex(0.0, 0.0));
        for (int a = 0; a < 3; ++a) {
          const std::vector<Complex> taa = sp.pairSpinTensor(k, a, a);
          for (size_t z = 0; z < scalar.size(); ++z)
            scalar[z] += taa[z];
        }
        const std::vector<Complex> ps = sp.pairScalar(k);
        std::vector<Complex> p1((size_t)dim * dim, Complex(0.0, 0.0));
        std::vector<Complex> p0((size_t)dim * dim, Complex(0.0, 0.0));
        for (int t = 0; t < 2; ++t) {
          const std::vector<double> p = sp.pairProjector(k, 1, t);
          const std::vector<double> q = sp.pairProjector(k, 0, t);
          for (size_t z = 0; z < p.size(); ++z) {
            p1[z] += Complex(p[z], 0.0);
            p0[z] += Complex(q[z], 0.0);
          }
        }
        std::vector<Complex> wantScalar(p1.size());
        for (int r = 0; r < dim; ++r)
          for (int c = 0; c < dim; ++c)
            wantScalar[(size_t)r * dim + c] =
                p1[(size_t)r * dim + c] -
                (r == c ? Complex(0.75, 0.0) : Complex(0.0, 0.0));
        scalarErr = std::max(scalarErr, maxAbsDiffC(scalar, ps));
        scalarErr = std::max(scalarErr, maxAbsDiffC(ps, wantScalar));
        for (int c = 0; c < 5; ++c) {
          const std::vector<Complex> sc = sp.pairTensor(k, c);
          const std::vector<Complex> sh = conjTranspose(sc, dim, dim);
          herm = std::max(herm, maxAbsDiffC(sc, sh));
          const std::vector<Complex> left = matMul(p0, sc, dim, dim, dim);
          const std::vector<Complex> right = matMul(sc, p0, dim, dim, dim);
          singletErr =
              std::max(singletErr, std::max(maxAbsC(left), maxAbsC(right)));
        }
        // All-M strength sum rule over every intermediate S', M_S'
        // sector (the rank-2 spin tensor reaches S' = S, S +- 1, S +- 2
        // within the A-spin spectrum).
        for (int col = 0; col < dim; ++col) {
          double y = 0.0;
          for (int twoSPrime = cs.A % 2; twoSPrime <= cs.A; twoSPrime += 2)
            for (int twoMS = -twoSPrime; twoMS <= twoSPrime; twoMS += 2) {
              const SpinIsospinSpace bra =
                  spinIsospinSpace(cs.A, twoSPrime, cs.twoT, twoMS, cs.twoT);
              for (int c = 0; c < 5; ++c) {
                const std::vector<Complex> block =
                    spinIsospinPairTensor(bra, sp, k, c);
                for (int r = 0; r < bra.dim; ++r)
                  y += std::norm(block[(size_t)r * dim + col]);
              }
            }
          const double want = p1[(size_t)col * dim + col].real();
          sumErr = std::max(sumErr, std::fabs(y - triplet * want));
        }
      }
      const double scaleRef = std::max(scale, 1e-30);
      std::printf("  A=%d pair tensor (dim %d): herm %.2e, sym %.2e, scalar "
                  "%.2e, sum rule %.2e, singlet %.2e\n",
                  cs.A, dim, herm, symm, scalarErr, sumErr, singletErr);
      CHECK(herm < 1e-12 * scaleRef);
      CHECK(symm < 1e-12 * scaleRef);
      CHECK(scalarErr < 1e-12 * scaleRef);
      CHECK(sumErr < 1e-12 * std::max(triplet, 1e-30));
      CHECK(singletErr < 1e-12 * scaleRef);
    }
  }

  // 3. Cross-sector blocks, Wigner-Eckart strength sum rules and the
  //    pair-summed annihilation identity on the SU(4)-singlet ground state.
  {
    auto strength = [](const SpinIsospinSpace &ground,
                       const std::vector<double> &e0, int pair, int twoSPrime,
                       int twoTPrime, int twoMT, int &Mcount) {
      // w0 = P^{t=0}_{pair} |e0> in the ground space (same M labels as the
      // ground). P^{t=0} = sum_s P^{s,0} is an isospin scalar.
      const int d0 = ground.dim;
      std::vector<std::complex<double>> w0((size_t)d0, Complex(0.0, 0.0));
      for (int s = 0; s < 2; ++s) {
        const std::vector<double> p = ground.pairProjector(pair, s, 0);
        for (int r = 0; r < d0; ++r) {
          double sum = 0.0;
          for (int c = 0; c < d0; ++c)
            sum += p[(size_t)r * d0 + c] * e0[(size_t)c];
          w0[(size_t)r] += Complex(sum, 0.0);
        }
      }
      double total = 0.0;
      Mcount = 0;
      for (int twoMS = -twoSPrime; twoMS <= twoSPrime; twoMS += 2) {
        const SpinIsospinSpace bra = spinIsospinSpace(
            ground.particles, twoSPrime, twoTPrime, twoMS, twoMT);
        ++Mcount;
        for (int c = 0; c < 5; ++c) {
          const std::vector<std::complex<double>> block =
              spinIsospinPairTensor(bra, ground, pair, c);
          for (int r = 0; r < bra.dim; ++r) {
            Complex sum(0.0, 0.0);
            for (int col = 0; col < d0; ++col)
              sum += block[(size_t)r * d0 + col] * w0[(size_t)col];
            total += std::norm(sum);
          }
        }
      }
      return total;
    };
    const double exact = 25.0 / (64.0 * kPi);

    // Triton: ground (S,T)=(1/2,1/2) SU(4) singlet; the pair spin tensor
    // (rank 2) reaches S'=3/2 only (S'=1/2 is triangle-forbidden).
    for (int twoMT : {1, -1}) {
      for (int twoMS : {1, -1}) {
        const SpinIsospinSpace ground = spinIsospinSpace(3, 1, 1, twoMS, twoMT);
        const std::vector<double> e0 = singletInternal(3, 1, 1);
        CHECK((int)e0.size() == ground.dim);
        for (int twoSPrime : {1, 3}) {
          for (int pair = 0; pair < 3; ++pair) {
            int count = 0;
            const double y =
                strength(ground, e0, pair, twoSPrime, 1, twoMT, count);
            CHECK(count == twoSPrime + 1);
            const double want = twoSPrime == 3 ? exact : 0.0;
            CHECK_CLOSE(y, want, std::max(1e-11 * exact, 1e-12));
          }
        }
        // Pair-summed internal tensor annihilates the SU(4) singlet:
        // sum_k S_c^{(k)} P^{t=0}_k e0 = 0 for every component.
        double summed = 0.0;
        for (int c = 0; c < 5; ++c) {
          std::vector<Complex> x((size_t)ground.dim, Complex(0.0, 0.0));
          for (int pair = 0; pair < 3; ++pair) {
            std::vector<Complex> w0((size_t)ground.dim, Complex(0.0, 0.0));
            for (int s = 0; s < 2; ++s) {
              const std::vector<double> p = ground.pairProjector(pair, s, 0);
              for (int r = 0; r < ground.dim; ++r) {
                double sum = 0.0;
                for (int col = 0; col < ground.dim; ++col)
                  sum += p[(size_t)r * ground.dim + col] * e0[(size_t)col];
                w0[(size_t)r] += Complex(sum, 0.0);
              }
            }
            const std::vector<Complex> sTensor = ground.pairTensor(pair, c);
            for (int r = 0; r < ground.dim; ++r) {
              Complex sum(0.0, 0.0);
              for (int col = 0; col < ground.dim; ++col)
                sum += sTensor[(size_t)r * ground.dim + col] * w0[(size_t)col];
              x[(size_t)r] += sum;
            }
          }
          for (int r = 0; r < ground.dim; ++r)
            summed += std::norm(x[(size_t)r]);
        }
        CHECK(summed < 1e-22);
      }
    }
    std::printf("  triton pair strength Y(1/2->3/2) = 25/(64 pi) = %.9f "
                "(M_S and M_T independent), Y(1/2->1/2) = 0\n",
                exact);

    // Alpha: ground (S,T)=(0,0) SU(4) singlet; only S'=2 contributes.
    {
      const SpinIsospinSpace ground = spinIsospinSpace(4, 0, 0);
      const std::vector<double> e0 = singletInternal(4, 0, 0);
      CHECK((int)e0.size() == ground.dim);
      for (int twoSPrime : {0, 2, 4}) {
        int count = 0;
        const double y = strength(ground, e0, 0, twoSPrime, 0, 0, count);
        CHECK(count == twoSPrime + 1);
        const double want = twoSPrime == 4 ? exact : 0.0;
        CHECK_CLOSE(y, want, std::max(1e-11 * exact, 1e-12));
      }
      // Pair-summed internal tensor annihilates the alpha SU(4) singlet.
      double summed = 0.0;
      for (int c = 0; c < 5; ++c) {
        std::vector<Complex> x((size_t)ground.dim, Complex(0.0, 0.0));
        for (int pair = 0; pair < 6; ++pair) {
          std::vector<Complex> w0((size_t)ground.dim, Complex(0.0, 0.0));
          for (int s = 0; s < 2; ++s) {
            const std::vector<double> p = ground.pairProjector(pair, s, 0);
            for (int r = 0; r < ground.dim; ++r) {
              double sum = 0.0;
              for (int col = 0; col < ground.dim; ++col)
                sum += p[(size_t)r * ground.dim + col] * e0[(size_t)col];
              w0[(size_t)r] += Complex(sum, 0.0);
            }
          }
          const std::vector<Complex> sTensor = ground.pairTensor(pair, c);
          for (int r = 0; r < ground.dim; ++r) {
            Complex sum(0.0, 0.0);
            for (int col = 0; col < ground.dim; ++col)
              sum += sTensor[(size_t)r * ground.dim + col] * w0[(size_t)col];
            x[(size_t)r] += sum;
          }
        }
        for (int r = 0; r < ground.dim; ++r)
          summed += std::norm(x[(size_t)r]);
      }
      CHECK(summed < 1e-22);
      std::printf("  alpha pair strength Y(0->2) = 25/(64 pi), "
                  "Y(0->0) = Y(0->1) = 0, pair sum annihilates singlet\n");
    }

    // Cross-sector Hermiticity and same-space consistency.
    {
      const SpinIsospinSpace ket = spinIsospinSpace(3, 1, 1);
      const SpinIsospinSpace bra = spinIsospinSpace(3, 3, 1, 3, 1);
      double herm = 0.0, same = 0.0, scale = 0.0;
      for (int c = 0; c < 5; ++c) {
        const auto fwd = spinIsospinPairTensor(bra, ket, 0, c);
        const auto bwd = spinIsospinPairTensor(ket, bra, 0, c);
        const auto adj = conjTranspose(bwd, ket.dim, bra.dim);
        scale = std::max(scale, maxAbsC(fwd));
        herm = std::max(herm, maxAbsDiffC(fwd, adj));
        const auto sameSpace = spinIsospinPairTensor(ket, ket, 0, c);
        same = std::max(same, maxAbsDiffC(sameSpace, ket.pairTensor(0, c)));
      }
      std::printf("  cross-sector tensor: hermiticity %.2e, same-space %.2e\n",
                  herm, same);
      CHECK(herm < 1e-12 * std::max(scale, 1e-30));
      CHECK(same < 1e-13 * std::max(scale, 1e-30));
    }
  }

  // 4. All-M L=2 (and L=0) explicit sector matrices equal the highest-weight
  //    ones (rotational M-independence).
  {
    struct Case {
      int A, twoS, twoT, twoSPrime, twoTPrime, L;
    };
    const Case cases[] = {{3, 1, 1, 1, 1, 2},
                          {3, 1, 1, 3, 1, 2},
                          {4, 0, 0, 4, 0, 2},
                          {3, 1, 1, 1, 1, 0}};
    for (const Case &cs : cases) {
      const int d = cs.A - 1;
      Basis basis;
      basis.particles = cs.A;
      basis.dim = d;
      basis.shapes = 1;
      basis.widths.assign((size_t)d * d, 0.0);
      for (int a = 0; a < d; ++a)
        basis.widths[(size_t)a * d + a] = 0.8 + 0.3 * a;
      basis.widths[1] = 0.2; // symmetric off-diagonal correlation
      basis.widths[(size_t)d] = 0.2;
      basis.directions.assign((size_t)d, 0.0);
      if (d > 1) {
        basis.directions[0] = 0.3;
        basis.directions[1] = 0.8;
      }
      const ExplicitSectorMatrices ref =
          buildExplicitSectorMatrices(cs.A, basis, cs.twoSPrime, cs.twoTPrime,
                                      cs.L, cs.twoSPrime, cs.twoTPrime);
      double err = 0.0;
      for (int twoMS = -cs.twoSPrime; twoMS <= cs.twoSPrime; twoMS += 2)
        for (int twoMT = -cs.twoTPrime; twoMT <= cs.twoTPrime; twoMT += 2) {
          const ExplicitSectorMatrices m = buildExplicitSectorMatrices(
              cs.A, basis, cs.twoSPrime, cs.twoTPrime, cs.L, twoMS, twoMT);
          CHECK(m.internalDim == ref.internalDim && m.orbitalL == ref.orbitalL);
          err = std::max(err, relDiffD(m.overlap, ref.overlap));
          err = std::max(err, relDiffD(m.kinetic, ref.kinetic));
          err = std::max(err, relDiffD(m.rho, ref.rho));
          err = std::max(err, relDiffD(m.central, ref.central));
          err = std::max(err, relDiffD(m.spin, ref.spin));
        }
      std::printf("  A=%d L=%d S=%d T=%d all-M sector matrices: rel %.2e\n",
                  cs.A, cs.L, cs.twoSPrime, cs.twoTPrime, err);
      CHECK(err < 1e-10);
    }
  }

  // 6. Stage C pair spin transition blocks: summing the diagonal s=0/1
  //    magnetic transitions over P^t recovers the pair projector, and the
  //    cross-space form matches the same-space form for identical spaces.
  {
    const int cases[][3] = {
        {2, 2, 0}, {3, 1, 1}, {3, 3, 1}, {4, 0, 0}, {4, 4, 0}};
    double worst = 0.0;
    for (const auto &cs : cases) {
      const SpinIsospinSpace sp = spinIsospinSpace(cs[0], cs[1], cs[2]);
      const int dim = sp.dim;
      for (int t = 0; t < 2; ++t) {
        for (int k = 0; k < cs[0] * (cs[0] - 1) / 2; ++k) {
          for (int s = 0; s < 2; ++s) {
            std::vector<double> sumDiag((size_t)dim * dim, 0.0);
            std::vector<double> sumAll((size_t)dim * dim, 0.0);
            const int nm = s == 1 ? 3 : 1;
            for (int mp = 0; mp < nm; ++mp)
              for (int ms = 0; ms < nm; ++ms) {
                const auto tr = sp.pairSpinTransition(k, s, t, mp, ms);
                const auto trX =
                    spinIsospinPairSpinTransition(sp, sp, k, s, t, mp, ms);
                CHECK(tr.size() == (size_t)dim * dim &&
                      trX.size() == (size_t)dim * dim);
                for (size_t z = 0; z < tr.size(); ++z) {
                  sumAll[z] += tr[z];
                  if (mp == ms)
                    sumDiag[z] += tr[z];
                  worst = std::max(worst, std::fabs(tr[z] - trX[z]));
                }
              }
            const auto proj = sp.pairProjector(k, s, t);
            for (size_t z = 0; z < proj.size(); ++z) {
              worst = std::max(worst, std::fabs(sumDiag[z] - proj[z]));
              worst = std::max(worst, std::fabs(sumAll[z] - proj[z]));
            }
          }
        }
      }
    }
    // Cross-space off-diagonal transition: |S=1,M_S=1><S=1,M_S=0| on A=2
    // with t=0 is the matrix element 1 between the two one-dimensional
    // spin magnetic sectors.
    const SpinIsospinSpace hi2 = spinIsospinSpace(2, 2, 0, 2, 0);
    const SpinIsospinSpace mid2 = spinIsospinSpace(2, 2, 0, 0, 0);
    const auto crossTr =
        spinIsospinPairSpinTransition(hi2, mid2, 0, 1, 0, 0, 1);
    CHECK(crossTr.size() == 1);
    CHECK_CLOSE(crossTr[0], 1.0, 1e-14);
    std::printf("  pair spin transition projector sum: max diff %.2e\n", worst);
    CHECK(worst < 1e-12);
  }
  return gausscode_test::finish("TestSpinTensor");
}
