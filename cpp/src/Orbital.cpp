// L=2 orbital (quadratic global-vector) primitive moments for P4b-3b:
// Wick-pairing Gaussian averages of linear-form products, the pair-local
// shifted inverse and the quadratic overlap/kinetic/rho/transition factors
// of CG_FewBody [eq:quadratic-primitive], [eq:wick-moment],
// [eq:quadratic-ops], [eq:quadratic-cross].
// Geometry-free: the permutation sum and spin-isospin algebra live in
// ExplicitSpin.cpp.
#include "gausscode/Orbital.h"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace gausscode {

namespace {

constexpr int kMaxForms = 6;

// A term c * prod_r L_r of a polynomial in the linear forms; quadratic
// prefactors, their derivatives and the inserted linear forms need at
// most 3 forms per product side and 6 in a Wick moment.
struct Term {
  double c{0.0};
  int n{0};
  LinearForm f[kMaxForms];
};

struct Poly {
  std::vector<Term> terms;
};

void addTerm(Poly &poly, double c, int n, const LinearForm *forms) {
  if (c == 0.0)
    return;
  Term t;
  t.c = c;
  t.n = n;
  for (int r = 0; r < n; ++r)
    t.f[r] = forms[r];
  poly.terms.push_back(t);
}

// Q_{u,w} = sum_{a<=b} c_ab (u.X_a)(u.X_b) with c_aa = w_aa and
// c_ab = 2 w_ab for a < b (symmetric w).
Poly quadraticForm(const double *u, const double *w, int d) {
  Poly poly;
  for (int a = 0; a < 3; ++a)
    for (int b = a; b < 3; ++b) {
      const double wab = w[a * 3 + b];
      if (wab == 0.0)
        continue;
      const double c = (a == b ? 1.0 : 2.0) * wab;
      const LinearForm f[2] = {makeLinearForm(u, a, d),
                               makeLinearForm(u, b, d)};
      addTerm(poly, c, 2, f);
    }
  return poly;
}

// d Q_{u,w} / d X_{m,gamma} = 2 u_m sum_b w_{gamma b} L(u, b).
Poly quadraticDerivative(const double *u, const double *w, int m, int gamma,
                         int d) {
  Poly poly;
  const double factor = 2.0 * u[m];
  for (int b = 0; b < 3; ++b) {
    const double c = factor * w[gamma * 3 + b];
    if (c == 0.0)
      continue;
    const LinearForm f = makeLinearForm(u, b, d);
    addTerm(poly, c, 1, &f);
  }
  return poly;
}

// The linear form (a . X_alpha) as a one-term polynomial.
Poly linearFormPoly(const double *a, int alpha, int d) {
  Poly poly;
  const LinearForm f = makeLinearForm(a, alpha, d);
  addTerm(poly, 1.0, 1, &f);
  return poly;
}

Poly multiply(const Poly &a, const Poly &b) {
  Poly out;
  for (const auto &ta : a.terms)
    for (const auto &tb : b.terms) {
      if (ta.n + tb.n > kMaxForms)
        throw std::logic_error("orbital polynomial degree exceeds 6 forms");
      Term t;
      t.c = ta.c * tb.c;
      t.n = ta.n + tb.n;
      for (int r = 0; r < ta.n; ++r)
        t.f[r] = ta.f[r];
      for (int r = 0; r < tb.n; ++r)
        t.f[ta.n + r] = tb.f[r];
      out.terms.push_back(t);
    }
  return out;
}

void appendScaled(Poly &dst, const Poly &src, double scale) {
  if (scale == 0.0)
    return;
  for (const auto &t : src.terms) {
    Term u;
    u.c = scale * t.c;
    u.n = t.n;
    for (int r = 0; r < t.n; ++r)
      u.f[r] = t.f[r];
    dst.terms.push_back(u);
  }
}

double moment(const Poly &poly, const double *C, int d) {
  double sum = 0.0;
  for (const auto &t : poly.terms)
    sum += t.c * gaussianFormMoment(t.f, t.n, C, d);
  return sum;
}

} // namespace

CartesianWeight solidHarmonicWeight(int component) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  CartesianWeight w{};
  switch (component) {
  case 0: { // Y_20 = sqrt(5/16pi)(2z^2 - x^2 - y^2)
    const double c = std::sqrt(5.0 / (16.0 * kPi));
    w = {-c, 0.0, 0.0, 0.0, -c, 0.0, 0.0, 0.0, 2.0 * c};
    return w;
  }
  case 1: { // sqrt(2) Re Y_21 = -sqrt(15/4pi) xz
    const double c = -0.5 * std::sqrt(15.0 / (4.0 * kPi));
    w = {0.0, 0.0, c, 0.0, 0.0, 0.0, c, 0.0, 0.0};
    return w;
  }
  case 2: { // sqrt(2) Im Y_21 = -sqrt(15/4pi) yz
    const double c = -0.5 * std::sqrt(15.0 / (4.0 * kPi));
    w = {0.0, 0.0, 0.0, 0.0, 0.0, c, 0.0, c, 0.0};
    return w;
  }
  case 3: { // sqrt(2) Re Y_22 = sqrt(15/16pi)(x^2 - y^2)
    const double c = std::sqrt(15.0 / (16.0 * kPi));
    w = {c, 0.0, 0.0, 0.0, -c, 0.0, 0.0, 0.0, 0.0};
    return w;
  }
  case 4: { // sqrt(2) Im Y_22 = sqrt(15/16pi) 2xy
    const double c = std::sqrt(15.0 / (16.0 * kPi));
    w = {0.0, c, 0.0, c, 0.0, 0.0, 0.0, 0.0, 0.0};
    return w;
  }
  default:
    throw std::invalid_argument("solidHarmonicWeight: component must be 0..4");
  }
}

CartesianWeight identityWeight() {
  return {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
}

LinearForm makeLinearForm(const double *a, int alpha, int d) {
  if (d < 1 || d > 5 || alpha < 0 || alpha > 2)
    throw std::invalid_argument("makeLinearForm: invalid dimension or alpha");
  LinearForm form;
  form.alpha = alpha;
  for (int k = 0; k < d; ++k)
    form.a[k] = a[k];
  return form;
}

double gaussianFormMoment(const LinearForm *forms, int m, const double *C,
                          int d) {
  if (m < 0 || m > kMaxForms)
    throw std::invalid_argument("gaussianFormMoment: unsupported order");
  if (m % 2)
    return 0.0;
  if (m == 0)
    return 1.0;
  if (d < 1 || d > 5)
    throw std::invalid_argument("gaussianFormMoment: unsupported dimension");
  // Wick's theorem: pair the first form with each partner of the same
  // Cartesian component and contract the Jacobi coefficients through C.
  const LinearForm &first = forms[0];
  double total = 0.0;
  for (int j = 1; j < m; ++j) {
    if (forms[j].alpha != first.alpha)
      continue;
    double contraction = 0.0;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        contraction += first.a[k] * C[k * d + l] * forms[j].a[l];
    if (contraction == 0.0)
      continue;
    LinearForm rest[kMaxForms];
    int nr = 0;
    for (int r = 1; r < m; ++r)
      if (r != j)
        rest[nr++] = forms[r];
    total += contraction * gaussianFormMoment(rest, nr, C, d);
  }
  return total;
}

double shiftPairInverse(const double *C, const double *n, double kappa, int d,
                        double *cPrime) {
  if (kappa == 0.0) {
    for (int k = 0; k < d * d; ++k)
      cPrime[k] = C[k];
    return 1.0;
  }
  double cn[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  double quad = 0.0;
  for (int a = 0; a < d; ++a) {
    for (int b = 0; b < d; ++b)
      cn[a] += C[a * d + b] * n[b];
    quad += n[a] * cn[a];
  }
  // CG_FewBody [eq:local-pair]: determinant lemma and rank-one inverse.
  const double denom = 1.0 + kappa * quad;
  const double update = kappa / denom;
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      cPrime[a * d + b] = C[a * d + b] - update * cn[a] * cn[b];
  return 1.0 / (denom * std::sqrt(denom));
}

double quadraticMean(const double *uket, const double *wket, const double *C,
                     int d) {
  return moment(quadraticForm(uket, wket, d), C, d);
}

double quadraticOverlap(const double *ubra, const double *wbra,
                        const double *uket, const double *wket, const double *C,
                        int d) {
  return moment(
      multiply(quadraticForm(ubra, wbra, d), quadraticForm(uket, wket, d)), C,
      d);
}

double quadraticKinetic(const double *Bbra, const double *ubra,
                        const double *wbra, const double *Bket,
                        const double *uket, const double *wket, const double *C,
                        int d) {
  // CG_FewBody [eq:quadratic-ops]: integrate by parts,
  //   T/K = 1/2 sum_mu <d_mu phi' | d_mu phi>,
  // with d_mu (Q G_B) = (d_mu Q - Q (B X)_mu) G_B.
  const Poly qBra = quadraticForm(ubra, wbra, d);
  const Poly qKet = quadraticForm(uket, wket, d);
  double total = 0.0;
  for (int m = 0; m < d; ++m)
    for (int gamma = 0; gamma < 3; ++gamma) {
      const Poly dqBra = quadraticDerivative(ubra, wbra, m, gamma, d);
      const Poly dqKet = quadraticDerivative(uket, wket, m, gamma, d);
      const Poly bxBra = linearFormPoly(&Bbra[m * d], gamma, d);
      const Poly bxKet = linearFormPoly(&Bket[m * d], gamma, d);
      double value = moment(multiply(dqBra, dqKet), C, d);
      value -= moment(multiply(multiply(dqBra, qKet), bxKet), C, d);
      value -= moment(multiply(multiply(qBra, bxBra), dqKet), C, d);
      value +=
          moment(multiply(multiply(qBra, bxBra), multiply(qKet, bxKet)), C, d);
      total += value;
    }
  return 0.5 * total;
}

double quadraticRho(const double *ubra, const double *wbra, const double *uket,
                    const double *wket, const double *C, int d) {
  const Poly qq =
      multiply(quadraticForm(ubra, wbra, d), quadraticForm(uket, wket, d));
  double total = 0.0;
  double axis[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int m = 0; m < d; ++m) {
    axis[m] = 1.0;
    for (int gamma = 0; gamma < 3; ++gamma) {
      const Poly dx = linearFormPoly(axis, gamma, d);
      total += moment(multiply(qq, multiply(dx, dx)), C, d);
    }
    axis[m] = 0.0;
  }
  return total;
}

double quadraticLineRho(const double *ubra, const double *wbra,
                        const double *uket, const double *wket, const double *a,
                        const double *C, int d) {
  const Poly qq =
      multiply(quadraticForm(ubra, wbra, d), quadraticForm(uket, wket, d));
  double total = 0.0;
  for (int gamma = 0; gamma < 3; ++gamma) {
    const Poly dx = linearFormPoly(a, gamma, d);
    total += moment(multiply(qq, multiply(dx, dx)), C, d);
  }
  return total;
}

double linearOverlap(const double *ubra, const double *uket, const double *C,
                     int d) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harm = 3.0 / (4.0 * kPi);
  const Poly p =
      multiply(linearFormPoly(ubra, 0, d), linearFormPoly(uket, 0, d));
  return harm * moment(p, C, d);
}

double linearKinetic(const double *Bbra, const double *ubra, const double *Bket,
                     const double *uket, const double *C, int d) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harm = 3.0 / (4.0 * kPi);
  const Poly lBra = linearFormPoly(ubra, 0, d);
  const Poly lKet = linearFormPoly(uket, 0, d);
  double total = 0.0;
  for (int m = 0; m < d; ++m)
    for (int gamma = 0; gamma < 3; ++gamma) {
      Poly pBra, pKet;
      if (gamma == 0) {
        addTerm(pBra, ubra[m], 0, nullptr);
        addTerm(pKet, uket[m], 0, nullptr);
      }
      appendScaled(pBra, multiply(lBra, linearFormPoly(&Bbra[m * d], gamma, d)),
                   -1.0);
      appendScaled(pKet, multiply(lKet, linearFormPoly(&Bket[m * d], gamma, d)),
                   -1.0);
      total += moment(multiply(pBra, pKet), C, d);
    }
  return 0.5 * harm * total;
}

double linearRho(const double *ubra, const double *uket, const double *C,
                 int d) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harm = 3.0 / (4.0 * kPi);
  const Poly ll =
      multiply(linearFormPoly(ubra, 0, d), linearFormPoly(uket, 0, d));
  double total = 0.0;
  double axis[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int m = 0; m < d; ++m) {
    axis[m] = 1.0;
    for (int gamma = 0; gamma < 3; ++gamma) {
      const Poly dx = linearFormPoly(axis, gamma, d);
      total += moment(multiply(ll, multiply(dx, dx)), C, d);
    }
    axis[m] = 0.0;
  }
  return harm * total;
}

double linearLineRho(const double *ubra, const double *uket, const double *a,
                     const double *C, int d) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harm = 3.0 / (4.0 * kPi);
  const Poly ll =
      multiply(linearFormPoly(ubra, 0, d), linearFormPoly(uket, 0, d));
  double total = 0.0;
  for (int gamma = 0; gamma < 3; ++gamma) {
    const Poly dx = linearFormPoly(a, gamma, d);
    total += moment(multiply(ll, multiply(dx, dx)), C, d);
  }
  return harm * total;
}

double scalarQuadraticTransition(const LinearForm &l1, const LinearForm &l2,
                                 const double *uket, const double *wket,
                                 const double *C, int d) {
  if (l1.alpha < 0 || l1.alpha > 2 || l2.alpha < 0 || l2.alpha > 2)
    throw std::invalid_argument(
        "scalarQuadraticTransition: invalid Cartesian component");
  Poly product = quadraticForm(uket, wket, d);
  Poly insert;
  const LinearForm forms[2] = {l1, l2};
  addTerm(insert, 1.0, 2, forms);
  product = multiply(product, insert);
  return moment(product, C, d);
}

} // namespace gausscode
