// R264: two-runner Set-0 core engine composition. The analytic engine owns
// A=2..4 and the cluster engine owns A=5 (S/P, P default) and A=6 (L=0).
#include "gausscode/Engine.h"

#include <memory>
#include <stdexcept>

namespace gausscode {
namespace {

class Set0CoreEngine final : public Engine {
 public:
  Set0CoreEngine()
      : analytic_(makeAnalyticEngine()), cluster_(makeClusterEngine()) {}

  std::string name() const override { return "analytic-set0-core"; }

  EngineCapabilities capabilities() const override {
    EngineCapabilities c;
    c.pairSeparable = true;
    c.derivativePair = true;
    c.manyBodyScalar = true;
    c.minManyBodyRank = 3;
    c.maxManyBodyRank = 4;
    c.maxParticles = 6;
    c.tables = false;
    c.radii = false;
    c.referenceSvm = true;
    c.referenceSvmMinParticles = 3;
    c.referenceSvmMaxParticles = 4;
    c.responseSvm = true;
    c.responseSvmMinParticles = 3;
    c.responseSvmMaxParticles = 4;
    c.responseShapeSvm = false;
    c.cluster = true;
    c.clusterMinParticles = 5;
    c.clusterMaxParticles = 6;
    return c;
  }

  void validateSupport(int particles,
                       const OperatorSet &operators) const override {
    if (particles == 0 || (particles >= 2 && particles <= 4)) {
      analytic_->validateSupport(particles, operators);
      return;
    }
    if (particles == 5 || particles == 6) {
      cluster_->validateSupport(particles, operators);
      return;
    }
    throw std::invalid_argument("set0-core engine supports A=2..6");
  }

  void validate(const RunRequest &request) const override {
    if (request.particles >= 2 && request.particles <= 4) {
      analytic_->validate(request);
      return;
    }
    if (request.particles == 5 || request.particles == 6) {
      cluster_->validate(request);
      return;
    }
    throw std::invalid_argument("set0-core engine supports A=2..6");
  }

  RunResult solve(const RunRequest &request) const override {
    if (request.particles >= 2 && request.particles <= 4)
      return analytic_->solve(request);
    if (request.particles == 5 || request.particles == 6)
      return cluster_->solve(request);
    throw std::invalid_argument("set0-core engine supports A=2..6");
  }

 private:
  std::unique_ptr<Engine> analytic_;
  std::unique_ptr<Engine> cluster_;
};

} // namespace

std::unique_ptr<Engine> makeSet0CoreEngine() {
  return std::make_unique<Set0CoreEngine>();
}

} // namespace gausscode
