#ifndef GAUSSCODE_SVMS_H
#define GAUSSCODE_SVMS_H

// Legacy/extended adapter entry points for reference SVM against a
// PerturbativeSectorSpec (table-driven Stage A/B and legacy driver paths).
// The reusable spatial/explicit SVM API lives in Svm.h and does not depend
// on PerturbativeSector.

#include "gausscode/PerturbativeSector.h"
#include "gausscode/Svm.h"

namespace gausscode {

// P6d-2 (R59): explicit-sector reference SVM against a spec-provided H0
// (table-driven Stage A: H0 table L=0 reference). Each candidate is a
// full reference-space rebuild and diagonalization; acceptance, statuses,
// targetLevel objective and checkpoint/restart match the explicit path, and
// the checkpoint options hash includes the table content fingerprints.
// SvmOptions.trapMev, overlapTolerance and physConst control the reference
// build on the spec overloads as on the non-table path (the spec supplies
// the tables/bases/sector; options override the run settings).
// P6d-3 (R62): when spec.iterateTensor is true (Stage B table-driven
// coupled reference group), each candidate shape is appended to both the
// L=0 basis and the L=2 basis (using its direction when present, otherwise
// a deterministic nonzero fallback direction) and scored by the coupled
// reference-group objective; the result carries the final l2Basis, D-wave
// weight and reference block count and the checkpoint stores the L=2
// basis. A candidate whose trial coupled reference group fails the dense
// certificate is rejected rather than aborting the run.
SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options);
// Stage B variant with an optional separate L=2 candidate generator: batches
// must match the L=0 generator in shape count when non-empty; empty batches
// fall back to deriving L=2 candidates from the L=0 batch (R62b).
SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options,
                               const SvmBasisGenerator &l2Generator);

} // namespace gausscode

#endif
