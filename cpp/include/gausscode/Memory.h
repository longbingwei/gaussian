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

// Predicted peak memory of a dense solve in bytes, by allocation class.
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
// spin-local A=3,4 path).
MemoryEstimate estimateMemory(int particles, const Basis &basis,
                              const Interaction &force);

// Physical memory and the default budget (75% of it).
std::size_t physicalMemoryBytes();
std::size_t defaultMemoryLimitBytes();

// Throws std::runtime_error with the estimate breakdown when it exceeds
// limitBytes (0 disables the check).
void enforceMemoryBudget(const MemoryEstimate &estimate,
                         std::size_t limitBytes);

} // namespace gausscode

#endif
