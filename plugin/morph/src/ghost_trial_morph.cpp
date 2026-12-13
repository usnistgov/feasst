#include <cmath>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/accumulator.h"
#include "system/include/system.h"
#include "monte_carlo/include/acceptance.h"
#include "monte_carlo/include/always_reject.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial.h"
#include "morph/include/trial_morph.h"
#include "morph/include/ghost_trial_morph.h"

namespace feasst {

FEASST_MAPPER(GhostTrialMorph, argtype({{"particle_type", "0"},
                                        {"particle_type_morph", "1"}}));

GhostTrialMorph::GhostTrialMorph() : Modify() {} // only use for deserialize_map.
GhostTrialMorph::~GhostTrialMorph() {}

void GhostTrialMorph::serialize(std::ostream& ostr) const {
  Stepper::serialize(ostr);
  feasst_serialize_version(2676, ostr);
  feasst_serialize_fstdr(morph_, ostr);
  feasst_serialize(criteria_, ostr);
  feasst_serialize(metropolis_prob_, ostr);
}

GhostTrialMorph::GhostTrialMorph(std::istream& istr) : Modify(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(2676 == version, version);
  feasst_deserialize_fstdr(&morph_, istr);
  feasst_deserialize(criteria_, istr);
  feasst_deserialize(metropolis_prob_, istr);
}

GhostTrialMorph::GhostTrialMorph(argtype * args) : Modify(args) {
  morph_ = std::make_shared<TrialMorphOneWay>(args);
  criteria_ = std::make_unique<AlwaysReject>();
  metropolis_prob_ = std::make_unique<Accumulator>();
}
GhostTrialMorph::GhostTrialMorph(argtype args) : GhostTrialMorph(&args) {
  feasst_check_all_used(args);
}

const Accumulator& GhostTrialMorph::metropolis_prob() const {
  return *metropolis_prob_;
}

void GhostTrialMorph::initialize(MonteCarlo * mc) {
  Modify::initialize(mc);
  System * system = mc->get_system();
  Criteria * criteria = mc->get_criteria();
  printer(header(*mc), output_file(mc->criteria()));
  const int conf = configuration_index();
  criteria_->set_current_energy(criteria->current_energy(conf), conf);
  criteria_->set_current_energy_profile(system->stored_energy_profile(conf), conf);
  criteria_->precompute(system);
  morph_->precompute(criteria_.get(), system);
}

void GhostTrialMorph::update(MonteCarlo * mc) {
  System * system = mc->get_system();
  Random * random = mc->get_random();
  Criteria * criteria = criteria_.get();
  morph_->attempt(criteria, system, random);
  const Acceptance& acc = morph_->accept();
  if (acc.reject()) {
    metropolis_prob_->accumulate(0.);
  } else {
    metropolis_prob_->accumulate(std::exp(acc.ln_metropolis_prob()));
  }
  morph_->revert(0, false, acc.reject(), system, criteria_.get());
}

std::string GhostTrialMorph::header(const MonteCarlo& mc) const {
  std::stringstream ss;
  ss << metropolis_prob_->status_header() << std::endl;
  return ss.str();
}

std::string GhostTrialMorph::write(MonteCarlo * mc) {
  std::stringstream ss;
  if (rewrite_header()) {
    ss << header(*mc);
  }
  ss << metropolis_prob_->status() << std::endl;
  return ss.str();
}

}  // namespace feasst
