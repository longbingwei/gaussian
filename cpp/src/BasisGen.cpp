// P8 native basis generation: deterministic seed frequencies, compact SU(4)
// families and spin-local X/R trial shapes (see BasisGen.h). The streams are
// native splitmix64/Halton, not NumPy/SciPy bit copies; extension property
// and SPD checks are enforced here.
#include "gausscode/BasisGen.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include "gausscode/Geometry.h"
namespace gausscode {
namespace {
constexpr double kPi = 3.14159265358979323846264338327950288;
struct Rng {
  uint64_t state;
  explicit Rng(uint64_t s) : state(s ? s : 0x123456789abcdefULL) {}
  uint64_t next() {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double uniform() {
    return (double)(next() >> 11) * (1.0 / 9007199254740992.0);
  }
  double uniform(double a, double b) { return a + (b - a) * uniform(); }
  double logUniform(double a, double b) {
    return std::exp(std::log(a) + (std::log(b) - std::log(a)) * uniform());
  }
  int integer(int n) {
    if (n < 1)
      throw std::invalid_argument("Rng::integer: n must be positive");
    return (int)(next() % (uint64_t)n);
  }
  double normal() {
    double u1 = std::max(uniform(), 1e-300);
    double u2 = uniform();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
  }
};
double halton(uint64_t index, int base) {
  double f = 1.0, r = 0.0;
  while (index > 0) {
    f /= base;
    r += f * (double)(index % (uint64_t)base);
    index /= (uint64_t)base;
  }
  return r;
}
using Mat = std::vector<double>;
Mat identity(int d) {
  Mat I((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i)
    I[(size_t)i * d + i] = 1.0;
  return I;
}
Mat outer(const double *a, const double *b, int d) {
  Mat out((size_t)d * d);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j)
      out[(size_t)i * d + j] = a[i] * b[j];
  return out;
}
void addScaled(Mat &a, const Mat &b, double scale) {
  if (a.size() != b.size())
    throw std::logic_error("addScaled size mismatch");
  for (size_t k = 0; k < a.size(); ++k)
    a[k] += scale * b[k];
}
bool spd(const Mat &B, int d) {
  Mat L((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = B[(size_t)i * d + j];
      for (int k = 0; k < j; ++k)
        s -= L[(size_t)i * d + k] * L[(size_t)j * d + k];
      if (i == j) {
        if (!(s > 0.0))
          return false;
        L[(size_t)i * d + j] = std::sqrt(s);
      } else {
        L[(size_t)i * d + j] = s / L[(size_t)j * d + j];
      }
    }
  }
  return true;
}
std::vector<double> lastJacobi(const Geometry &geo, int which = -1) {
  const int A = geo.particles(), d = geo.dim();
  const auto &jac = geo.jacobiT();
  int row = which < 0 ? A - 1 : which;
  std::vector<double> out((size_t)d);
  for (int k = 0; k < d; ++k)
    out[(size_t)k] = jac[(size_t)row * d + k];
  return out;
}
} // namespace
double seedFrequency(int particles, int ell, const Interaction &force,
                     const PhysConst &physConst) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("seedFrequency supports A=2..6");
  if (ell < 0)
    throw std::invalid_argument("seedFrequency: invalid ell");
  if (force.kind != "separable" && force.kind != "local" &&
      force.kind != "spin-local")
    throw std::invalid_argument("seedFrequency: unknown force kind");
  const int d = particles - 1;
  const double pairs = 0.5 * particles * d;
  const int radial = particles == 5 ? (ell ? 1 : 2) : 0;
  const double strength = force.strengthMev - force.spinMev;
  const double K = physConst.K();
  const double R2 = force.rangeFm * force.rangeFm;
  auto energy = [&](double h) {
    const double b2 = K / h;
    double pairFactor = 0.0;
    if (force.kind == "separable") {
      const double q = (4.0 * b2 - R2) / (4.0 * b2 + R2);
      pairFactor = std::pow(1.0 - q * q, 1.5);
      if (particles == 5)
        pairFactor *= ell ? 0.75 : (0.625 + 0.1875 * q * q);
    } else {
      const double q = 2.0 * b2 / (R2 + 2.0 * b2);
      pairFactor = std::pow(1.0 - q, 1.5);
      if (particles == 5)
        pairFactor *=
            ell ? (1.0 - q / 4.0) : (1.0 - q / 2.0 + 5.0 * q * q / 16.0);
    }
    return (0.75 * d + 0.5 * radial) * h + pairs * strength * pairFactor;
  };
  const int ngrid = 161;
  std::vector<double> grid((size_t)ngrid), vals((size_t)ngrid);
  const double lo = 0.05, hi = 180.0;
  for (int i = 0; i < ngrid; ++i) {
    grid[(size_t)i] = lo * std::pow(hi / lo, (double)i / (ngrid - 1));
    vals[(size_t)i] = energy(grid[(size_t)i]);
  }
  std::vector<int> minima;
  for (int i = 1; i + 1 < ngrid; ++i)
    if (vals[(size_t)i] < vals[(size_t)i - 1] &&
        vals[(size_t)i] < vals[(size_t)i + 1])
      minima.push_back(i);
  if (minima.empty())
    return K / R2;
  int best = minima[0];
  for (int i : minima)
    if (vals[(size_t)i] < vals[(size_t)best])
      best = i;
  double a = grid[(size_t)best - 1], b = grid[(size_t)best + 1];
  const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
  double c = b - gr * (b - a), dd = a + gr * (b - a);
  double fc = energy(c), fd = energy(dd);
  for (int it = 0; it < 200; ++it) {
    if (fc < fd) {
      b = dd;
      dd = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = energy(c);
    } else {
      a = c;
      c = dd;
      fc = fd;
      dd = a + gr * (b - a);
      fd = energy(dd);
    }
  }
  return 0.5 * (a + b);
}
Basis compactBasis(int particles, int count, uint64_t seed,
                   const Interaction &force, const PhysConst &physConst) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("compactBasis supports A=2..6");
  if (count < 1)
    throw std::invalid_argument("compactBasis: count must be positive");
  const Geometry geo(particles);
  const int d = particles - 1;
  const auto &pairDirs = geo.directions();
  const int npair = geo.nPairs();
  std::vector<double> edges((size_t)npair * d);
  for (size_t k = 0; k < edges.size(); ++k)
    edges[k] = std::sqrt(2.0) * pairDirs[k];
  std::vector<Mat> shapes;
  std::vector<std::vector<double>> directions;
  auto add = [&](const Mat &shape, const std::vector<double> &dir) {
    if (!spd(shape, d))
      throw std::runtime_error("compactBasis generated a non-SPD width");
    shapes.push_back(shape);
    directions.push_back(dir);
  };
  const auto jacLast = lastJacobi(geo);
  const std::array<int, 2> sectors =
      particles == 5 ? std::array<int, 2>{1, 0} : std::array<int, 2>{0, -1};
  const Mat I = identity(d);
  for (int ell : sectors) {
    if (ell < 0)
      continue;
    const double width =
        seedFrequency(particles, ell, force, physConst) / physConst.K();
    Mat reference((size_t)d * d);
    for (size_t k = 0; k < reference.size(); ++k)
      reference[k] = width * I[k];
    add(reference, jacLast);
    if (particles == 5 && ell == 0) {
      const auto r = lastJacobi(geo);
      const Mat rr = outer(r.data(), r.data(), d);
      for (double offset : {-0.002, 0.002, -0.008, 0.008}) {
        Mat shape = reference;
        addScaled(shape, rr, offset);
        add(shape, jacLast);
      }
    }
    const Mat pair0 = outer(pairDirs.data(), pairDirs.data(), d);
    const double R2 = force.rangeFm * force.rangeFm;
    const double finalW = 4.0 / R2;
    for (int k = 0; k < 8; ++k) {
      const double frac = 0.03 * std::pow(1.0 / 0.03, (double)k / 7.0);
      const double deformation = frac * (finalW - width);
      Mat shape = reference;
      addScaled(shape, pair0, deformation);
      add(shape, jacLast);
      if (ell == 1)
        add(shape, lastJacobi(geo, 0));
    }
  }
  Rng rng(seed);
  const size_t prescribed = shapes.size();
  (void)prescribed;
  int generated = 0;
  while ((int)shapes.size() < count) {
    const auto last = jacLast;
    if (particles == 5 && generated % 5 == 0) {
      Mat core = I, along = outer(last.data(), last.data(), d);
      addScaled(core, along, -1.0);
      for (double &x : core)
        x *= rng.uniform(0.18, 0.80);
      const double rel = std::exp(std::log(0.23) + 0.85 * rng.normal());
      Mat shape = core;
      addScaled(shape, along, rel);
      static const int coreIdx[6] = {0, 1, 2, 4, 5, 7};
      for (int idx : coreIdx) {
        const double w = rng.logUniform(std::exp(-6.0), std::exp(-1.0));
        const Mat e =
            outer(&edges[(size_t)idx * d], &edges[(size_t)idx * d], d);
        addScaled(shape, e, w);
      }
      add(shape, last);
    } else if (generated % 3 == 0 || particles == 2) {
      Mat shape((size_t)d * d, 0.0);
      for (int k = 0; k < npair; ++k) {
        const double w = rng.logUniform(std::exp(-5.5), std::exp(-0.45));
        const Mat e = outer(&edges[(size_t)k * d], &edges[(size_t)k * d], d);
        addScaled(shape, e, w);
      }
      add(shape, last);
    } else {
      Mat shape((size_t)d * d, 0.0);
      const double base = rng.uniform(0.10, 0.67);
      for (int k = 0; k < d * d; ++k)
        shape[(size_t)k] = base * I[(size_t)k];
      std::vector<int> indices((size_t)npair);
      for (int k = 0; k < npair; ++k)
        indices[(size_t)k] = k;
      for (int k = npair - 1; k > 0; --k) {
        const int j = rng.integer(k + 1);
        std::swap(indices[(size_t)k], indices[(size_t)j]);
      }
      const int nactive = rng.integer(npair - 1) + 2;
      for (int k = 0; k < std::min(nactive, npair); ++k) {
        const int idx = indices[(size_t)k];
        const double w = rng.logUniform(std::exp(-4.5), std::exp(-0.75));
        const Mat e =
            outer(&edges[(size_t)idx * d], &edges[(size_t)idx * d], d);
        addScaled(shape, e, w);
      }
      std::vector<double> dir = last;
      if (generated % 2 != 0) {
        const int row = rng.integer(particles);
        dir = lastJacobi(geo, row);
      }
      add(shape, dir);
    }
    ++generated;
  }
  Basis out;
  out.particles = particles;
  out.dim = d;
  out.shapes = (int)shapes.size();
  for (const Mat &m : shapes)
    out.widths.insert(out.widths.end(), m.begin(), m.end());
  for (const auto &v : directions)
    out.directions.insert(out.directions.end(), v.begin(), v.end());
  return out;
}
Basis trialShapes(int particles, const Interaction &force, int count,
                  uint64_t seed, const PhysConst &physConst) {
  if (particles != 3 && particles != 4)
    throw std::invalid_argument("trialShapes supports spin-local A=3,4");
  if (count < 1)
    throw std::invalid_argument("trialShapes: count must be positive");
  const Geometry geo(particles);
  const int d = particles - 1;
  const auto &pairDirs = geo.directions();
  const int npair = geo.nPairs();
  const Mat I = identity(d);
  const double qref = force.rangeFm * force.rangeFm *
                      seedFrequency(particles, 0, force, physConst) /
                      physConst.K();
  std::vector<Mat> shapes;
  auto addShape = [&](const Mat &shape) {
    if (!spd(shape, d))
      throw std::runtime_error("trialShapes generated a non-SPD width");
    shapes.push_back(shape);
  };
  addShape(I);
  for (size_t k = 0; k < shapes.size(); ++k)
    for (double &x : shapes[k])
      x *= qref;
  for (double scale : {0.12, 0.28, 0.5, 0.76, 1.22, 1.7, 2.7, 4.5}) {
    Mat shape((size_t)d * d);
    for (int k = 0; k < d * d; ++k)
      shape[(size_t)k] = qref * scale * I[(size_t)k];
    addShape(shape);
  }
  const Mat pair0 = outer(pairDirs.data(), pairDirs.data(), d);
  for (double fac : {0.55, 1.0, 1.65})
    for (double rel : {0.26, 0.52, 0.79, 1.19, 1.52, 2.05, 3.1, 5.0}) {
      Mat shape((size_t)d * d);
      for (int k = 0; k < d * d; ++k)
        shape[(size_t)k] = qref * fac * I[(size_t)k];
      addScaled(shape, pair0, qref * fac * (rel - 1.0));
      addShape(shape);
    }
  Mat htree = I;
  if (particles == 4) {
    htree.assign((size_t)d * d, 0.0);
    auto unit = [&](int idx) {
      std::vector<double> v((size_t)d);
      for (int k = 0; k < d; ++k)
        v[(size_t)k] = pairDirs[(size_t)idx * d + k];
      return v;
    };
    const auto u0 = unit(0), ul = unit(npair - 1);
    for (int k = 0; k < d; ++k) {
      htree[(size_t)0 * d + k] = u0[(size_t)k];
      htree[(size_t)1 * d + k] = ul[(size_t)k];
    }
    const auto &jac = geo.jacobiT();
    const double v[4] = {1.0, 1.0, -1.0, -1.0};
    for (int k = 0; k < d; ++k) {
      double s = 0.0;
      for (int j = 0; j < 4; ++j)
        s += jac[(size_t)j * d + k] * v[j];
      htree[(size_t)2 * d + k] = 0.5 * s;
    }
  }
  static const int primes[] = {2,  3,  5,  7,  11, 13, 17, 19,
                               23, 29, 31, 37, 41, 43, 47, 53};
  const int haltonDim = 1 + npair + d;
  if (haltonDim > 16)
    throw std::logic_error("trialShapes: too many Halton primes");
  Rng rng(seed);
  std::vector<double> shifts((size_t)haltonDim);
  for (double &x : shifts)
    x = rng.uniform();
  auto point = [&](int k) {
    std::vector<double> u((size_t)haltonDim);
    for (int p = 0; p < haltonDim; ++p) {
      const uint64_t idx = (uint64_t)(k + 1);
      double v = halton(idx, primes[p]) + shifts[(size_t)p];
      if (v >= 1.0)
        v -= 1.0;
      u[(size_t)p] = v;
    }
    return u;
  };
  Mat unit0 = outer(pairDirs.data(), pairDirs.data(), d);
  for (int k = 0; (int)shapes.size() < count; ++k) {
    const auto u = point(k);
    Mat B((size_t)d * d, 0.0);
    const int kind = k % 6;
    if (kind == 0 || kind == 1) {
      std::vector<double> widths((size_t)d);
      for (int j = 0; j < d; ++j)
        widths[(size_t)j] =
            qref * std::exp(std::log(0.07) + u[(size_t)(haltonDim - d + j)] *
                                                 std::log(5.5 / 0.07));
      if (k % 2)
        std::sort(widths.begin(), widths.end(), std::greater<double>());
      const Mat &tree = kind == 1 ? htree : I;
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double s = 0.0;
          for (int c = 0; c < d; ++c)
            s += widths[(size_t)c] * tree[(size_t)c * d + a] *
                 tree[(size_t)c * d + b];
          B[(size_t)a * d + b] = s;
        }
    } else if (kind == 2 || kind == 3) {
      const double base =
          qref * std::exp(std::log(0.09) + u[0] * std::log(2.3 / 0.09));
      for (int z = 0; z < d * d; ++z)
        B[(size_t)z] = base * I[(size_t)z];
      const double c0 =
          qref * std::exp(std::log(0.055) + u[1] * std::log(5.0 / 0.055));
      const double c1 =
          qref * std::exp(std::log(0.055) + u[2] * std::log(5.0 / 0.055));
      const int second = (kind == 3 && particles == 4) ? npair - 1 : 1;
      const Mat e0 = outer(pairDirs.data(), pairDirs.data(), d);
      const double *p2 = &pairDirs[(size_t)second * d];
      const Mat e1 = outer(p2, p2, d);
      for (int z = 0; z < d * d; ++z)
        B[(size_t)z] += c0 * e0[(size_t)z] + c1 * e1[(size_t)z];
    } else {
      const double base =
          qref * std::exp(std::log(0.04) + u[0] * std::log(1.2 / 0.04));
      for (int z = 0; z < d * d; ++z)
        B[(size_t)z] = base * I[(size_t)z];
      for (int p = 0; p < npair; ++p) {
        const double c =
            qref * std::exp(std::log(0.009) +
                            u[(size_t)(1 + p)] * std::log(3.8 / 0.009));
        const double *n = &pairDirs[(size_t)p * d];
        for (int a = 0; a < d; ++a)
          for (int b = 0; b < d; ++b)
            B[(size_t)a * d + b] += c * n[a] * n[b];
      }
    }
    addShape(B);
  }
  Basis out;
  out.particles = particles;
  out.dim = d;
  out.shapes = count;
  for (int k = 0; k < count; ++k)
    out.widths.insert(out.widths.end(), shapes[(size_t)k].begin(),
                      shapes[(size_t)k].end());
  out.directions.assign((size_t)count * d, 0.0);
  return out;
}
} // namespace gausscode
