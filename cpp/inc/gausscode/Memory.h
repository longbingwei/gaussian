#ifndef GAUSSCODE_MEMORY_H
#define GAUSSCODE_MEMORY_H

#include <cstddef>
#include <string>

#include "Basis.h"
#include "Interaction.h"

namespace gausscode {

// Overflow-checked product of three sizes (plan sec. 4 P2); throws
// std::overflow_error naming the quantity.
std::size_t checkedProduct3(std::size_t a, std::size_t b, std::size_t c,
                            const char *what);

// Predicted peak memory of a solve in bytes, broken down by allocation class
// (plan sec. 4 P2). The classes cover the rotated/compact ket buffers, the
// kernel's projected spectators, raw and typed 8-slot outputs, primitive and
// canonical operators (including C and the Ritz Hamiltonian), and LAPACK
// workspace. The estimate is conservative and allocation-free.
struct MemoryEstimate {
  std::size_t basisBytes{0};     // rotated / compact ket buffers
  std::size_t kernelBytes{0};    // projected spectator array of the kernel
  std::size_t slotBytes{0};      // raw and typed 8-slot buffers
  std::size_t operatorBytes{0};  // primitive/canonical operators, C, Ritz H
  std::size_t workspaceBytes{0}; // LAPACK eigensolver workspace
  std::size_t total() const {
    return basisBytes + kernelBytes + slotBytes + operatorBytes +
           workspaceBytes;
  }
  std::string describe() const;
};

// Optimal LAPACKE_dsyevd workspace (double work + int iwork) for an n x n
// symmetric eigenproblem with eigenvectors, queried from LAPACK.
std::size_t symEigenWorkspaceBytes(int n);

// Peak memory of solving on this basis (SU(4) spatial path for A=2..6 or
// spin-local A=3,4 path); optional ketWeights mirrors the spatialMatrices
// weight override (A=6 non-tau-invariant overrides keep every permutation).
MemoryEstimate estimateMemory(int particles, const Basis &basis,
                              const Interaction &force,
                              const std::vector<double> *ketWeights = nullptr,
                              int extraPotentialOperators = 0);

// Conservative peak-memory estimate for the explicit-sector perturbation
// driver (A=3,4 spin-local): reference L=0 matrices plus every allowed
// rank-2 L=2 channel block and explicit many-body term matrices, on top of
// the spin-local basis estimate. Clamps to the exact driver layout rather
// than ignoring L=2 or force.terms.
MemoryEstimate estimatePerturbativeMemory(int particles, const Basis &basis0,
                                          const Basis &basis2,
                                          const Interaction &force, int twoS,
                                          int twoT, bool iterateTensor = false);

// Physical memory and the default budget (75% of it).
std::size_t physicalMemoryBytes();
std::size_t defaultMemoryLimitBytes();

// Throws std::runtime_error with the estimate breakdown when it exceeds
// limitBytes (0 disables the check). The CLI preflight runs this before any
// large allocation; the estimate is informational and does not reserve memory.
void enforceMemoryBudget(const MemoryEstimate &estimate,
                         std::size_t limitBytes);

} // namespace gausscode

#endif
