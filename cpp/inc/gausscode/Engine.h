#ifndef GAUSSCODE_ENGINE_H
#define GAUSSCODE_ENGINE_H

// R252: replaceable engine port. Runners/services depend on this interface
// and OperatorModel only; concrete engines may reuse core analytic
// primitives or later kernels without exposing their types.

#include <memory>
#include <string>

#include "gausscode/OperatorModel.h"

namespace gausscode {

struct EngineCapabilities {
  bool pairSeparable{true};
  bool manyBodyScalar{true};
  int minManyBodyRank{3};
  int maxManyBodyRank{4};
  int maxParticles{4};
  bool tables{false};
  bool radii{false};
  bool referenceSvm{true};
  int referenceSvmMinParticles{3};
  int referenceSvmMaxParticles{4};
  bool responseSvm{true};
  int responseSvmMinParticles{3};
  int responseSvmMaxParticles{4};
  bool responseShapeSvm{false};
  // R263: A=5/6 derivative-free Set-0 cluster capability boundary.
  bool cluster{false};
  int clusterMinParticles{5};
  int clusterMaxParticles{6};
};

class Engine {
 public:
  virtual ~Engine() = default;
  virtual std::string name() const = 0;
  virtual EngineCapabilities capabilities() const = 0;
  // Validate operator content and (when particles != 0) the particle
  // count without requiring a basis/sector/request. Used by capabilities
  // and preflight so metadata never advertises unsupported inputs.
  virtual void validateSupport(int particles,
                               const OperatorSet &operators) const = 0;
  // Full request validation used before any solve/preflight.
  virtual void validate(const RunRequest &request) const = 0;
  virtual RunResult solve(const RunRequest &request) const = 0;
};

// Initial Set-0-core analytic engine (PairSeparable + ManyBodyScalar
// 3NF/4NF, L=0 reference block, energy-only; radii deferred to O64). R263
// adds the A=5/6 cluster capability boundary (cluster=false); the cluster
// engine follows in the next slice.
std::unique_ptr<Engine> makeAnalyticEngine();

} // namespace gausscode

#endif
