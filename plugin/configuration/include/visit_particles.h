
#ifndef FEASST_CONFIGURATION_VISIT_PARTICLES_H_
#define FEASST_CONFIGURATION_VISIT_PARTICLES_H_

namespace feasst {

class LoopOneBody;
class ParticleFactory;
class Select;

class VisitParticles {
 public:
  void loop(const ParticleFactory& particles,
            LoopOneBody * loop,
            const Select& select);
  virtual ~VisitParticles() {}
};

class LoopOneBody {
 public:
  void visit(VisitParticles * visitor,
             const ParticleFactory& particles,
             const Select& select) {
    visitor->loop(particles, this, select);
  }
  virtual void work(const ParticleFactory& particles,
                    const int particle_index,
                    const int site_index) const = 0;
  virtual ~LoopOneBody() {}
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_VISIT_PARTICLES_H_
