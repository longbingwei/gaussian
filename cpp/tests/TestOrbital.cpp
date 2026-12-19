// P4b-3b L=2 orbital (quadratic global-vector) primitive moments: Hohenberg-
// Kohn-like exact identities, rotational covariance of the five real
// harmonics, the w = I (rho_u^2) scalar reduction, an independent product
// Gauss-Hermite quadrature check, the transition kernel structure and the
// pair-local shifted inverse.
#include "TestHarness.h"

#include <array>
#include <cmath>
#include <vector>

#include "gausscode/Orbital.h"
#include "gausscode/SpinLocal.h"

using namespace gausscode;

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

// Inverse of a small symmetric positive definite matrix via SpinLocal's
// closed form (row-major d x d).
void invert(const double *m, int d, double *inverse, double &det) {
  det = inverseDeterminant(m, d, inverse);
}

// C = (Bbra + Bket)^{-1} for d <= 3.
void summedInverse(const double *Bbra, const double *Bket, int d, double *C) {
  double sum[9] = {};
  for (int k = 0; k < d * d; ++k)
    sum[k] = Bbra[k] + Bket[k];
  double det = 0.0;
  invert(sum, d, C, det);
}

} // namespace

int main() {
  // 1. Isotropic single shape is an exact harmonic-oscillator eigenstate:
  //    <T/K> = (1 + 3d/4)/sigma^2, <rho^2> = sigma^2 (2 + 3d/2) and
  //    <Y_20(u)^2> = 15 q^2/(4 pi) with q = u^T (2B)^{-1} u.
  for (int d = 1; d <= 3; ++d) {
    const double sigma = 1.3;
    double B[9] = {};
    double C[9] = {};
    for (int a = 0; a < d; ++a) {
      B[a * d + a] = 1.0 / (sigma * sigma);
      C[a * d + a] = 0.5 * sigma * sigma;
    }
    const double u[5] = {0.4, -0.7, 0.2, 0.0, 0.0};
    const CartesianWeight w = solidHarmonicWeight(0);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      q += u[a] * C[a * d + a] * u[a];
    const double ov = quadraticOverlap(u, w.data(), u, w.data(), C, d);
    const double wantOv = 15.0 / (4.0 * kPi) * q * q;
    CHECK_CLOSE(ov, wantOv, 1e-12 * wantOv);
    const double kin = quadraticKinetic(B, u, w.data(), B, u, w.data(), C, d);
    CHECK_CLOSE(kin / ov, (1.0 + 0.75 * d) / (sigma * sigma), 1e-11);
    const double rho = quadraticRho(u, w.data(), u, w.data(), C, d);
    CHECK_CLOSE(rho / ov, sigma * sigma * (2.0 + 1.5 * d), 1e-11);
    CHECK_CLOSE(quadraticMean(u, w.data(), C, d), 0.0, 1e-13);
  }

  // 1b. L=1 linear global-vector moment identities.
  for (int d = 1; d <= 3; ++d) {
    const double b = 1.3;
    double B[9] = {}, C[9] = {};
    for (int a = 0; a < d; ++a) {
      B[a * d + a] = b;
      C[a * d + a] = 0.5 / b;
    }
    const double u[5] = {0.4, -0.7, 0.2, 0.0, 0.0};
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      q += u[a] * C[a * d + a] * u[a];
    const double harm = 3.0 / (4.0 * kPi);
    const double ov = linearOverlap(u, u, C, d);
    CHECK_CLOSE(ov, harm * q, 1e-12 * std::max(ov, 1e-30));
    const double kin = linearKinetic(B, u, B, u, C, d);
    CHECK_CLOSE(kin / ov, b * (3.0 * d + 2.0) / 4.0, 1e-11);
    const double rho = linearRho(u, u, C, d);
    CHECK_CLOSE(rho / ov, (3.0 * d + 2.0) / (2.0 * b), 1e-11);
    // Summing linearLineRho over the Jacobi unit rows recovers linearRho.
    double sumLine = 0.0;
    for (int m = 0; m < d; ++m) {
      double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      e[m] = 1.0;
      sumLine += linearLineRho(u, u, e, C, d);
    }
    CHECK_CLOSE(sumLine, rho, 1e-12 * std::max(rho, 1e-30));
  }
  {
    const int d = 3;
    const double Bbra[9] = {0.9, 0.25, 0.1, 0.25, 1.1, -0.15, 0.1, -0.15, 0.8};
    const double Bket[9] = {1.3, -0.15, 0.05, -0.15, 0.7, 0.2, 0.05, 0.2, 1.0};
    const double ubra[5] = {0.5, -0.3, 0.7, 0.0, 0.0};
    const double uket[5] = {-0.2, 0.8, 0.1, 0.0, 0.0};
    double C[9];
    summedInverse(Bbra, Bket, d, C);
    double q = 0.0;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        q += ubra[k] * C[k * d + l] * uket[l];
    const double want = 3.0 / (4.0 * kPi) * q;
    const double got = linearOverlap(ubra, uket, C, d);
    CHECK_CLOSE(got, want, 1e-11 * std::max(std::fabs(want), 1e-30));
  }

  // 2. Rotational covariance: the five real L=2 harmonics give identical
  //    diagonal matrices for arbitrary unequal bra/ket shapes and vanish
  //    between different components.
  {
    const int d = 3;
    const double Bbra[9] = {0.9, 0.25, 0.1, 0.25, 1.1, -0.15, 0.1, -0.15, 0.8};
    const double Bket[9] = {1.3, -0.15, 0.05, -0.15, 0.7, 0.2, 0.05, 0.2, 1.0};
    const double ubra[5] = {0.5, -0.3, 0.7, 0.0, 0.0};
    const double uket[5] = {-0.2, 0.8, 0.1, 0.0, 0.0};
    double C[9];
    summedInverse(Bbra, Bket, d, C);
    double refOv = 0.0, refKin = 0.0, refRho = 0.0, scale = 0.0;
    for (int c = 0; c < 5; ++c) {
      const CartesianWeight w = solidHarmonicWeight(c);
      const double ov = quadraticOverlap(ubra, w.data(), uket, w.data(), C, d);
      const double kin =
          quadraticKinetic(Bbra, ubra, w.data(), Bket, uket, w.data(), C, d);
      const double rho = quadraticRho(ubra, w.data(), uket, w.data(), C, d);
      if (c == 0) {
        refOv = ov;
        refKin = kin;
        refRho = rho;
        scale = std::fabs(ov);
      } else {
        CHECK_CLOSE(ov, refOv, 1e-11 * std::max(scale, 1e-30));
        CHECK_CLOSE(kin, refKin, 1e-11 * std::max(std::fabs(refKin), 1e-30));
        CHECK_CLOSE(rho, refRho, 1e-11 * std::max(std::fabs(refRho), 1e-30));
      }
      CHECK_CLOSE(quadraticMean(uket, w.data(), C, d), 0.0, 1e-13);
      for (int c2 = c + 1; c2 < 5; ++c2) {
        const CartesianWeight w2 = solidHarmonicWeight(c2);
        CHECK_CLOSE(quadraticOverlap(ubra, w.data(), uket, w2.data(), C, d),
                    0.0, 1e-11 * std::max(scale, 1e-30));
      }
    }
    CHECK(scale > 1e-6);
    std::printf("  component invariant: N %.12g kin %.12g rho %.12g\n", refOv,
                refKin, refRho);

    // 3. w = I is rho_u^2: <rho_{u'}^2 rho_u^2>_C = 9 a b + 6 c^2 with
    //    c = u'^T C u, a = u^T C u, b = u'^T C u'; <rho_u^2>_C = 3 a.
    const CartesianWeight id = identityWeight();
    double a = 0.0, b = 0.0, cc = 0.0;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l) {
        a += uket[k] * C[k * d + l] * uket[l];
        b += ubra[k] * C[k * d + l] * ubra[l];
        cc += ubra[k] * C[k * d + l] * uket[l];
      }
    const double quartic =
        quadraticOverlap(ubra, id.data(), uket, id.data(), C, d);
    CHECK_CLOSE(quartic, 9.0 * a * b + 6.0 * cc * cc,
                1e-11 * std::fabs(quartic));
    CHECK_CLOSE(quadraticMean(uket, id.data(), C, d), 3.0 * a,
                1e-12 * std::fabs(3.0 * a));
  }

  // 4. Independent product Gauss-Hermite quadrature in the eigenbasis of
  //    M = Bbra + Bket (exact for polynomial x Gaussian) for d = 2.
  {
    const int d = 2;
    const double Bbra[4] = {0.9, 0.25, 0.25, 1.1};
    const double Bket[4] = {1.3, -0.15, -0.15, 0.7};
    const double ubra[5] = {0.5, -0.3, 0.0, 0.0, 0.0};
    const double uket[5] = {-0.2, 0.8, 0.0, 0.0, 0.0};
    const CartesianWeight w = solidHarmonicWeight(0);
    double C[4];
    summedInverse(Bbra, Bket, d, C);
    // M = Bbra + Bket = R diag(lambda) R^T.
    const double p = Bbra[0] + Bket[0], q = Bbra[1] + Bket[1],
                 r = Bbra[3] + Bket[3];
    const double theta = 0.5 * std::atan2(2.0 * q, p - r);
    const double ct = std::cos(theta), st = std::sin(theta);
    const double lambda1 =
        0.5 * (p + r) + std::sqrt(0.25 * (p - r) * (p - r) + q * q);
    const double lambda2 =
        0.5 * (p + r) - std::sqrt(0.25 * (p - r) * (p - r) + q * q);
    const double i1 = 1.0 / std::sqrt(lambda1), i2 = 1.0 / std::sqrt(lambda2);
    const double Minvhalf[4] = {ct * ct * i1 + st * st * i2,
                                ct * st * (i1 - i2), ct * st * (i1 - i2),
                                st * st * i1 + ct * ct * i2};
    // 8-point Gauss-Hermite nodes and weights for exp(-x^2).
    static const double kX[8] = {-2.9306374202572440, -1.9816567566958430,
                                 -1.1571937124467802, -0.3811869902073221,
                                 0.3811869902073221,  1.1571937124467802,
                                 1.9816567566958430,  2.9306374202572440};
    static const double kW[8] = {0.0001996040722114, 0.0170779830074135,
                                 0.2078023258148919, 0.6611470125582413,
                                 0.6611470125582413, 0.2078023258148919,
                                 0.0170779830074135, 0.0001996040722114};
    const double c20 = std::sqrt(5.0 / (16.0 * kPi));
    const int vars = 3 * d;
    long long total = 1;
    for (int v = 0; v < vars; ++v)
      total *= 8;
    double qOverlap = 0.0, qKinetic = 0.0, qRho = 0.0, qTransition = 0.0;
    double qLineRho = 0.0;
    const double l1a[2] = {0.6, 0.8}, l2a[2] = {-0.5, 0.4};
    const double lineA[2] = {0.3, -0.7};
    const LinearForm l1 = makeLinearForm(l1a, 2, d);
    const LinearForm l2 = makeLinearForm(l2a, 2, d);
    for (long long index = 0; index < total; ++index) {
      long long t = index;
      double weight = 1.0;
      double Y[2][3] = {};
      for (int v = 0; v < vars; ++v) {
        const int node = (int)(t % 8);
        t /= 8;
        const int row = v / 3, col = v % 3;
        Y[row][col] = std::sqrt(2.0) * kX[node];
        weight *= kW[node] / std::sqrt(kPi);
      }
      double X[2][3] = {};
      for (int k = 0; k < d; ++k)
        for (int l = 0; l < d; ++l)
          for (int col = 0; col < 3; ++col)
            X[k][col] += Minvhalf[k * d + l] * Y[l][col];
      auto quadratic = [&](const double *u, double *s) {
        for (int col = 0; col < 3; ++col)
          s[col] = u[0] * X[0][col] + u[1] * X[1][col];
        return c20 * (2.0 * s[2] * s[2] - s[0] * s[0] - s[1] * s[1]);
      };
      double sBra[3], sKet[3];
      const double QB = quadratic(ubra, sBra);
      const double QK = quadratic(uket, sKet);
      const double dQB[3] = {-2.0 * c20 * sBra[0], -2.0 * c20 * sBra[1],
                             4.0 * c20 * sBra[2]};
      const double dQK[3] = {-2.0 * c20 * sKet[0], -2.0 * c20 * sKet[1],
                             4.0 * c20 * sKet[2]};
      double rho2 = 0.0, kin = 0.0;
      for (int k = 0; k < d; ++k) {
        double bxBra[3] = {0, 0, 0}, bxKet[3] = {0, 0, 0};
        for (int l = 0; l < d; ++l)
          for (int col = 0; col < 3; ++col) {
            bxBra[col] += Bbra[k * d + l] * X[l][col];
            bxKet[col] += Bket[k * d + l] * X[l][col];
          }
        for (int col = 0; col < 3; ++col) {
          rho2 += X[k][col] * X[k][col];
          const double gBra = dQB[col] * ubra[k] - QB * bxBra[col];
          const double gKet = dQK[col] * uket[k] - QK * bxKet[col];
          kin += gBra * gKet;
        }
      }
      qOverlap += weight * QB * QK;
      qKinetic += weight * 0.5 * kin;
      qRho += weight * QB * QK * rho2;
      const double L1 = l1a[0] * X[0][2] + l1a[1] * X[1][2];
      const double L2 = l2a[0] * X[0][2] + l2a[1] * X[1][2];
      qTransition += weight * L1 * L2 * QK;
      double line2 = 0.0;
      for (int col = 0; col < 3; ++col) {
        const double v = lineA[0] * X[0][col] + lineA[1] * X[1][col];
        line2 += v * v;
      }
      qLineRho += weight * QB * QK * line2;
    }
    const double eOverlap =
        quadraticOverlap(ubra, w.data(), uket, w.data(), C, d);
    const double eKinetic =
        quadraticKinetic(Bbra, ubra, w.data(), Bket, uket, w.data(), C, d);
    const double eRho = quadraticRho(ubra, w.data(), uket, w.data(), C, d);
    const double eTransition =
        scalarQuadraticTransition(l1, l2, uket, w.data(), C, d);
    const double eLineRho =
        quadraticLineRho(ubra, w.data(), uket, w.data(), lineA, C, d);
    CHECK_CLOSE(qOverlap, eOverlap, 1e-11 * std::fabs(eOverlap));
    CHECK_CLOSE(qKinetic, eKinetic, 1e-10 * std::fabs(eKinetic));
    CHECK_CLOSE(qRho, eRho, 1e-10 * std::fabs(eRho));
    CHECK(std::fabs(eTransition) > 1e-3);
    CHECK_CLOSE(qTransition, eTransition, 1e-10 * std::fabs(eTransition));
    CHECK(std::fabs(eLineRho) > 1e-3);
    CHECK_CLOSE(qLineRho, eLineRho, 1e-10 * std::fabs(eLineRho));
    std::printf("  quadrature vs Wick: N %.9g/%.9g T %.9g/%.9g rho %.9g/%.9g\n",
                qOverlap, eOverlap, qKinetic, eKinetic, qRho, eRho);
  }

  // 5. Transition kernel structure: <L1 L2 Q_{u,w}>_C is traceless in the
  //    Cartesian indices and factorizes as 2 w_{ab} (C u)_k (C u)_l.
  {
    const int d = 3;
    const double Bket[9] = {1.2, 0.1, -0.05, 0.1, 0.85, 0.2, -0.05, 0.2, 1.05};
    double invB[9], detB = 0.0;
    invert(Bket, d, invB, detB);
    double C[9];
    for (int k = 0; k < 9; ++k)
      C[k] = 0.5 * invB[k];
    const double u[5] = {0.4, -0.6, 0.75, 0.0, 0.0};
    double Cu[3] = {0, 0, 0};
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        Cu[k] += C[k * d + l] * u[l];
    const double a[5] = {0.3, -0.5, 0.8, 0.0, 0.0};
    for (int comp = 0; comp < 5; ++comp) {
      const CartesianWeight w = solidHarmonicWeight(comp);
      double trace = 0.0;
      for (int alpha = 0; alpha < 3; ++alpha) {
        const LinearForm f = makeLinearForm(a, alpha, d);
        trace += scalarQuadraticTransition(f, f, u, w.data(), C, d);
      }
      CHECK_CLOSE(trace, 0.0, 1e-12);
      for (int k = 0; k < d; ++k) {
        double ek[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        ek[k] = 1.0;
        for (int l = 0; l < d; ++l) {
          double el[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
          el[l] = 1.0;
          for (int alpha = 0; alpha < 3; ++alpha)
            for (int beta = 0; beta < 3; ++beta) {
              const LinearForm f1 = makeLinearForm(ek, alpha, d);
              const LinearForm f2 = makeLinearForm(el, beta, d);
              const double got =
                  scalarQuadraticTransition(f1, f2, u, w.data(), C, d);
              const double want = 2.0 * w[alpha * 3 + beta] * Cu[k] * Cu[l];
              CHECK_CLOSE(got, want, 1e-11 * std::max(std::fabs(want), 1e-12));
            }
        }
      }
    }
    // 6. Pair-local shifted inverse: C' = (C^{-1} + kappa n n^T)^{-1} and
    //    the determinant ratio (1 + kappa n^T C n)^{-3/2}.
    const double n[5] = {0.6, -0.5, 0.4, 0.0, 0.0};
    const double kappa = 4.0;
    double M[9], detM = 0.0;
    invert(C, d, M, detM);
    double quad = 0.0;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        quad += n[k] * C[k * d + l] * n[l];
    double Mprime[9], invMprime[9] = {}, detMprime = 0.0;
    for (int k = 0; k < d * d; ++k)
      Mprime[k] = M[k];
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        Mprime[k * d + l] += kappa * n[k] * n[l];
    invert(Mprime, d, invMprime, detMprime);
    double Cprime[9];
    const double ratio = shiftPairInverse(C, n, kappa, d, Cprime);
    CHECK_CLOSE(ratio, std::pow(1.0 + kappa * quad, -1.5), 1e-12);
    // detM is det(C) = det(M)^{-1}, so det(M')/det(M) = detMprime * detM.
    CHECK_CLOSE(detMprime * detM, 1.0 + kappa * quad, 1e-10);
    for (int a2 = 0; a2 < d; ++a2)
      for (int b2 = 0; b2 < d; ++b2) {
        double prod = 0.0;
        for (int k = 0; k < d; ++k)
          prod += Mprime[a2 * d + k] * Cprime[k * d + b2];
        CHECK_CLOSE(prod, a2 == b2 ? 1.0 : 0.0, 1e-11);
      }
  }
  return gausscode_test::finish("TestOrbital");
}
