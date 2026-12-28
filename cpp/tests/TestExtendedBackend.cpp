// R294: minimal compile/link and runtime smoke test for the opt-in extended
// backend. Extended-only builds must have a tested configuration even when
// the legacy CLI is disabled.
#include "TestHarness.h"

#include <cmath>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/BasisGen.h"
#include "gausscode/Interaction.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Svm.h"

using namespace gausscode;

int main() {
  const PhysConst pc;
  const Interaction sep = defaultInteraction("separable");
  const Basis all = compactBasis(3, 6, 513, sep, pc);
  Basis init;
  init.particles = all.particles;
  init.dim = all.dim;
  init.shapes = 4;
  init.widths.assign(all.widths.begin(), all.widths.begin() + 4 * 4);
  init.directions.assign(all.directions.begin(),
                         all.directions.begin() + 4 * 2);
  Basis pool;
  pool.particles = all.particles;
  pool.dim = all.dim;
  pool.shapes = 2;
  pool.widths.assign(all.widths.begin() + 4 * 4, all.widths.begin() + 6 * 4);
  pool.directions.assign(all.directions.begin() + 4 * 2,
                         all.directions.begin() + 6 * 2);
  CHECK(concatBasis(init, pool).shapes == 6);

  SvmBasisGenerator gen = [pool](int batch, uint64_t) {
    return batch == 0 ? pool : Basis{};
  };
  SvmOptions options;
  options.maxShapes = 6;
  options.batchSize = 2;
  options.maxBatches = 1;
  options.energyTolerance = 1e-10;
  options.overlapTolerance = 1e-8;
  const SvmResult result = referenceSvm(3, sep, init, gen, options);
  CHECK(result.basis.shapes >= init.shapes && result.basis.shapes <= 6);
  CHECK(std::isfinite(result.initialEnergy) &&
        std::isfinite(result.finalEnergy));
  CHECK(result.finalEnergy <= result.initialEnergy + 1e-8);
  CHECK(!svmStatusName(result.status).empty());
  return gausscode_test::finish("TestExtendedBackend");
}
