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
  bool derivativePair{false};
  bool manyBodyScalar{true};
  int minManyBodyRank{3};
  int maxManyBodyRank{4};
  // Maximum particle count this engine can solve. Capability contexts below
  // this limit may still be unsupported by a narrower backend; use
  // Engine::validateSupport and the range fields for the typed boundary.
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

// Set-0 core analytic engine (PairSeparable + ManyBodyScalar 3NF/4NF,
// L=0 reference block, energy-only; radii deferred to O64). R264 adds the
// A=5/6 derivative-free cluster engine: A=5 S/P (P default), A=6 L=0.
std::unique_ptr<Engine> makeAnalyticEngine();
std::unique_ptr<Engine> makeClusterEngine();
// Two-runner Set-0 core engine: dispatches A=2..4 to the analytic engine
// and A=5/6 to the cluster engine with merged capabilities.
std::unique_ptr<Engine> makeSet0CoreEngine();

} // namespace gausscode

#endif
