// Overflow-checked size arithmetic and conservative memory preflight for
// native solves (plan sec. 4 P2). Estimates are allocation-free and used
// before the solve allocates rotated kets, kernel slots and operators.
#include "gausscode/Memory.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>

#ifdef __APPLE__
#include <sys/sysctl.h>
#else
#include <unistd.h>
#endif

#include "gausscode/Sector.h"
#include "gausscode/Symmetry.h"

// Fortran LAPACK entry point for the workspace query of dsyevd (the
// MacPorts lapacke.h exposes only the high-level LAPACKE_* wrappers).
extern "C" void dsyevd_(const char *jobz, const char *uplo, const int *n,
                        double *a, const int *lda, double *w, double *work,
                        const int *lwork, int *iwork, const int *liwork,
                        int *info, std::size_t jobzLen, std::size_t uploLen);

namespace gausscode {

namespace {

// A! for the permutation count (A <= 6, fits size_t).
std::size_t factorial(int n) {
  std::size_t f = 1;
  for (int i = 2; i <= n; ++i)
    f *= (std::size_t)i;
  return f;
}

// Human-readable MiB used in the profile/error messages.
double toMb(std::size_t bytes) {
  return static_cast<double>(bytes) / (1024.0 * 1024.0);
}

} // namespace

// Compute a*b*c with overflow checks before each multiplication; throws
// std::overflow_error naming the caller's quantity.
std::size_t checkedProduct3(std::size_t a, std::size_t b, std::size_t c,
                            const char *what) {
  const std::size_t max = std::numeric_limits<std::size_t>::max();
  if (a != 0 && b > max / a)
    throw std::overflow_error(std::string("size overflow in ") + what);
  const std::size_t ab = a * b;
  if (c != 0 && ab > max / c)
    throw std::overflow_error(std::string("size overflow in ") + what);
  return ab * c;
}

// Query LAPACK dsyevd for its optimal double/int workspace (bytes) with
// jobz='V', uplo='L'. LAPACKE's header on this host lacks the workspace-query
// helper, so the Fortran symbol is called directly.
std::size_t symEigenWorkspaceBytes(int n) {
  if (n <= 0)
    return 0;
  char jobz = 'V', uplo = 'L';
  int nn = n, lda = std::max(1, n), lwork = -1, liwork = -1, info = 0;
  double work[1] = {0.0}, a[1] = {0.0}, w[1] = {0.0};
  int iwork[1] = {0};
  dsyevd_(&jobz, &uplo, &nn, a, &lda, w, work, &lwork, iwork, &liwork, &info, 1,
          1);
  if (info != 0 || !(work[0] >= 1.0) || iwork[0] < 1)
    throw std::runtime_error("LAPACK dsyevd workspace query failed");
  const std::size_t lworkOpt = static_cast<std::size_t>(work[0]);
  const std::size_t liworkOpt = static_cast<std::size_t>(iwork[0]);
  return checkedProduct3(lworkOpt, 8, 1, "dsyevd work") +
         checkedProduct3(liworkOpt, 4, 1, "dsyevd iwork");
}

// Estimate peak memory by allocation class. Spin-local uses the (4n x 4n)
// internal basis (SpinMatrices + canonicalize copies/operators); SU(4)
// counts rotated/compact ket buffers, separable projected spectators, raw and
// typed 8-slot outputs, operator copies/map/Ritz H, many-body term blocks and
// rotated ket temporaries, plus the dense eigensolver workspace.
MemoryEstimate estimateMemory(int particles, const Basis &basis,
                              const Interaction &force,
                              const std::vector<double> *ketWeights,
                              int extraPotentialOperators) {
  if (extraPotentialOperators < 0)
    throw std::invalid_argument(
        "estimateMemory: extraPotentialOperators must be nonnegative");
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("estimateMemory supports A=2..6");
  if (basis.particles != particles || basis.dim != particles - 1 ||
      basis.shapes < 1)
    throw std::invalid_argument("estimateMemory: basis dimensions do not "
                                "match particles");
  MemoryEstimate e;
  const std::size_t n = static_cast<std::size_t>(basis.shapes);
  if (force.kind == "spin-local") {
    if (particles != 2 && particles != 3 && particles != 4 && particles != 5 &&
        particles != 6)
      throw std::invalid_argument(
          "The spin-local memory estimate supports A=2..6");
    if (particles == 2) {
      const std::size_t N = n;
      const std::size_t sq =
          checkedProduct3(N, N, 8, "spin-local A=2 matrices");
      e.operatorBytes = (5 + 3 + 3 + 4 + 2) * sq;
      e.workspaceBytes = symEigenWorkspaceBytes((int)N);
      return e;
    }
    const std::size_t components =
        particles == 3 || particles == 4 ? 4 : (particles == 5 ? 4 : 6);
    const std::size_t N = components * n;
    const std::size_t sq = checkedProduct3(N, N, 8, "spin-local matrices");
    if (particles == 5 || particles == 6) {
      // ClusterSpinMatrices (5 full matrices), operators, canonicalize
      // copies, map C/Ritz outputs and the pair-block table; extra
      // potential operators and many-body-term blocks add one each.
      const std::size_t npair = (std::size_t)particles * (particles - 1) / 2;
      const std::size_t pairBlockBytes = checkedProduct3(
          checkedProduct3(factorial(particles), npair, 1,
                          "cluster pair blocks"),
          components * components, 8, "cluster pair block bytes");
      const std::size_t extra =
          static_cast<std::size_t>(extraPotentialOperators) +
          force.terms.size();
      e.operatorBytes = (15 + extra) * sq + pairBlockBytes;
      e.workspaceBytes = symEigenWorkspaceBytes((int)N);
      return e;
    }
    // Bump buffers around the canonicalize copies/operators: 6 or 5 key
    // matrices (A=3/4), operators + norm, canonicalize copies and outputs
    // including the proton insertion at A=3, map C and Ritz Hamiltonian.
    const std::size_t keys = particles == 3 ? 6 : 5;   // SpinMatrices
    const std::size_t ops = particles == 3 ? 5 : 4;    // norm + 3 (+ proton)
    const std::size_t copies = particles == 3 ? 5 : 4; // canonicalize copies
    // Canonical outputs (3 + proton), map C and the Ritz Hamiltonian;
    // optional many-body term blocks add one operator each.
    e.operatorBytes = (keys + ops + copies + 4 + 2 + force.terms.size()) * sq;
    e.workspaceBytes = symEigenWorkspaceBytes((int)N);
    return e;
  }
  const int d = particles - 1;
  const std::size_t np = factorial(particles);
  const std::size_t entries = static_cast<std::size_t>(
      ketEntryCount(particles, basis.shapes, basis.widths, ketWeights));
  const std::size_t ud = static_cast<std::size_t>(d);
  // Rotated and compact ket buffers (doubles) and the ket lists (entry index
  // int + weight double, 12 bytes per entry).
  e.basisBytes = checkedProduct3(n, np, ud * ud, "rotated widths") * 8 +
                 checkedProduct3(n, np, ud, "rotated directions") * 8 +
                 checkedProduct3(entries, ud * ud, 1, "compact widths") * 8 +
                 checkedProduct3(entries, ud, 1, "compact directions") * 8 +
                 checkedProduct3(entries, 1, 1, "ket lists") * 12;
  const std::size_t npair = ud * (ud + 1) / 2;
  const std::size_t spectatorDoubles = ud * ud - ud + 1;
  // The separable branch precomputes projected spectators (one d x d frame
  // per pair and entry); local forces project on the fly and need no such
  // persistent buffer.
  if (force.kind == "separable")
    e.kernelBytes = checkedProduct3(
        checkedProduct3(entries, npair, 1, "kernel projected pairs"),
        spectatorDoubles, 8, "kernel projected spectators");
  const std::size_t sq = checkedProduct3(n, n, 8, "square matrix");
  // Raw legacy-layout output plus the slot-major typed copy (8 slots each).
  e.slotBytes = 2 * 8 * sq; // raw and typed 8-slot buffers
  // Primitive operators (4), canonicalize copies (4), canonical outputs
  // (3), map C (1), the assembled Ritz Hamiltonian (1), two n x n blocks
  // per many-body term and the rotated-ket temporaries of the term kernel.
  e.operatorBytes =
      (13 + 2 * static_cast<std::size_t>(force.terms.size())) * sq;
  // Many-body terms store two n x n blocks per term and rotate ket widths,
  // directions for their subset projectors (entries * (d^2 + d) doubles).
  if (!force.terms.empty())
    e.operatorBytes +=
        checkedProduct3(entries, ud * ud + ud, 1, "multi-force rotated kets") *
        8;
  e.workspaceBytes = symEigenWorkspaceBytes((int)n);
  return e;
}

MemoryEstimate estimatePerturbativeMemory(int particles, const Basis &basis0,
                                          const Basis &basis2,
                                          const Interaction &force, int twoS,
                                          int twoT, bool iterateTensor) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument(
        "estimatePerturbativeMemory supports A=2..4 explicit sectors");
  if (particles == 2 && iterateTensor)
    throw std::invalid_argument(
        "estimatePerturbativeMemory: A=2 has no Stage B coupled reference");
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "estimatePerturbativeMemory requires the spin-local basis force");
  const int d = particles - 1;
  for (const Basis *b : {&basis0, &basis2}) {
    if (b->particles != particles || b->dim != d || b->shapes < 1 ||
        (int)b->widths.size() != b->shapes * d * d)
      throw std::invalid_argument(
          "estimatePerturbativeMemory: basis does not match the sector");
  }
  Interaction base = force;
  base.terms.clear();
  MemoryEstimate e = estimateMemory(particles, basis0, base);
  auto squareBytes = [](std::size_t n, const char *what) {
    return checkedProduct3(n, n, 8, what);
  };
  const int dim0 = spinIsospinSpace(particles, twoS, twoT).dim;
  const std::size_t n0 = static_cast<std::size_t>(basis0.shapes);
  const std::size_t n2 = static_cast<std::size_t>(basis2.shapes);
  const std::size_t N0 = static_cast<std::size_t>(dim0) * n0;
  // Reference L=0 explicit matrices, canonicalize copies/insertions and
  // many-body term blocks.
  e.operatorBytes +=
      12 * squareBytes(N0, "perturbative reference matrices") +
      2 * force.terms.size() *
          squareBytes(N0, "perturbative reference many-body blocks");
  std::size_t maxN = N0;
  if (particles == 2) {
    if (maxN <= static_cast<std::size_t>(std::numeric_limits<int>::max()))
      e.workspaceBytes = std::max(
          e.workspaceBytes, symEigenWorkspaceBytes(static_cast<int>(maxN)));
    return e;
  }
  const int parity = particles % 2;
  std::size_t maxN2 = 0;
  for (int twoSp = parity; twoSp <= particles; twoSp += 2) {
    if (std::abs(twoS - 4) > twoSp || twoSp > twoS + 4)
      continue;
    const int dimSp = spinIsospinSpace(particles, twoSp, twoT).dim;
    const std::size_t N2 = static_cast<std::size_t>(dimSp) * n2;
    maxN = std::max(maxN, N2);
    maxN2 = std::max(maxN2, N2);
    const std::size_t channels =
        static_cast<std::size_t>(twoSp + 1) * 5; // M' count times 5 components
    // One explicitSectorStates set per allowed spin (maps/H0/term blocks) plus
    // the per-channel retained block maps and H0 copies.
    e.operatorBytes +=
        8 * squareBytes(N2, "perturbative L=2 spin matrices") +
        2 * channels * squareBytes(N2, "perturbative L=2 channel blocks") +
        2 * force.terms.size() *
            squareBytes(N2, "perturbative L=2 many-body blocks");
  }
  if (iterateTensor) {
    // Stage B coupled reference group: L=0 plus one J' block per maximal-spin
    // multiplet (nJ = particles + 1), dense H0/W1/W2 retained operators and
    // the block-local radii/source matrices.
    const std::size_t nJ = static_cast<std::size_t>(particles + 1);
    const std::size_t dimFull = N0 + nJ * maxN2;
    e.operatorBytes +=
        6 * squareBytes(dimFull, "perturbative Stage B dense operators") +
        4 * nJ * squareBytes(maxN2, "perturbative Stage B J' blocks");
    maxN = std::max(maxN, dimFull);
  }
  if (maxN <= static_cast<std::size_t>(std::numeric_limits<int>::max()))
    e.workspaceBytes = std::max(e.workspaceBytes,
                                symEigenWorkspaceBytes(static_cast<int>(maxN)));
  return e;
}

// Total physical RAM in bytes via sysctl on macOS and sysconf on POSIX;
// returns 0 if the query fails (the caller then disables the default cap).
std::size_t physicalMemoryBytes() {
#ifdef __APPLE__
  std::uint64_t bytes = 0;
  std::size_t len = sizeof(bytes);
  if (sysctlbyname("hw.memsize", &bytes, &len, nullptr, 0) != 0 || bytes == 0)
    return 0;
  return static_cast<std::size_t>(bytes);
#else
  const long pages = sysconf(_SC_PHYS_PAGES);
  const long page = sysconf(_SC_PAGE_SIZE);
  if (pages <= 0 || page <= 0)
    return 0;
  return static_cast<std::size_t>(pages) * static_cast<std::size_t>(page);
#endif
}

// Default preflight budget: 75% of physical RAM (0 when unknown).
std::size_t defaultMemoryLimitBytes() {
  const std::size_t physical = physicalMemoryBytes();
  return physical == 0 ? 0 : (physical / 4) * 3;
}

// One-line breakdown of the estimate in MiB for profile/error messages.
std::string MemoryEstimate::describe() const {
  std::ostringstream out;
  out.setf(std::ios::fixed);
  out.precision(1);
  out << "memory estimate " << toMb(total()) << " MB (basis "
      << toMb(basisBytes) << " MB, kernel " << toMb(kernelBytes)
      << " MB, slots " << toMb(slotBytes) << " MB, operators "
      << toMb(operatorBytes) << " MB, workspace " << toMb(workspaceBytes)
      << " MB)";
  return out.str();
}

// Throw when the estimate exceeds limitBytes (0 disables the check); the
// message includes the breakdown and the CLI remediation hints.
void enforceMemoryBudget(const MemoryEstimate &estimate,
                         std::size_t limitBytes) {
  if (limitBytes == 0 || estimate.total() <= limitBytes)
    return;
  std::ostringstream out;
  out.setf(std::ios::fixed);
  out.precision(1);
  out << estimate.describe() << " exceeds the limit " << toMb(limitBytes)
      << " MB; raise --max-memory-gb or reduce the basis";
  throw std::runtime_error(out.str());
}

} // namespace gausscode
