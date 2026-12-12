#include <cmath>
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/utils.h"
#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "math/include/formula.h"
#include "math/include/accumulator.h"
#include "math/include/utils_math.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/ghost_trial_volume.h"

namespace feasst {

FEASST_MAPPER(GhostTrialVolume,);

GhostTrialVolume::~GhostTrialVolume() {}

void GhostTrialVolume::serialize(std::ostream& ostr) const {
  Stepper::serialize(ostr);
  feasst_serialize_version(8948, ostr);
  feasst_serialize(delta_volume_fraction_, ostr);
  feasst_serialize(delta_volume_, ostr);
}

GhostTrialVolume::GhostTrialVolume(std::istream& istr) : Modify(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 8948, "version: " << version << ". GhostTrialVolume has " <<
    "changed, and old checkpoints cannot be restarted.");
  feasst_deserialize(&delta_volume_fraction_, istr);
  feasst_deserialize(&delta_volume_, istr);
}

GhostTrialVolume::GhostTrialVolume(argtype * args) : Modify(args) {
  if (used("delta_volume", *args)) {
    WARN("GhostTrialVolume::delta_volume is deprecated. " <<
      "Use delta_volume_fraction instead.");
    ASSERT(!used("delta_volume_fraction", *args),
      "delta_volume and delta_volume_fraction cannot both be given.");
    delta_volume_ = dble("delta_volume", args);
    ASSERT(delta_volume_ != 0., "delta_volume cannot be zero.");
  }
  delta_volume_fraction_ = dble("delta_volume_fraction", args, 1e-4);
  const double size = std::abs(delta_volume_fraction_);
  ASSERT(size > 0. && delta_volume_fraction_ > -1., "delta_volume_fraction: " <<
    delta_volume_fraction_ << " must be nonzero and greater than -1.");
  if (size > 0.001 || size < 1e-6) {
    WARN("delta_volume_fraction: " << delta_volume_fraction_ << " is too " <<
      (size > 0.001 ? "large" : "small") << " for an accurate pressure.");
  }
}
GhostTrialVolume::GhostTrialVolume(argtype args) : GhostTrialVolume(&args) {
  feasst_check_all_used(args);
}

void GhostTrialVolume::initialize(MonteCarlo * mc) {
  Modify::initialize(mc);
}

void GhostTrialVolume::update(MonteCarlo * mc) {
  System * system = mc->get_system();
  DEBUG("updating");
  const int config_id = configuration_index();
  const double en_old = mc->criteria().current_energy(config_id);
  if (delta_volume_ == 0.) {
    delta_volume_ = delta_volume_fraction_*
      configuration(*system).domain().volume();
  }
  argtype args;
  args.insert({"configuration", str(config_id)});
  system->change_volume(delta_volume_, args);
  const double en_new = system->energy(config_id);
  system->change_volume(-delta_volume_, args);
  const double volume = configuration(*system).domain().volume();
  const double num_particles = configuration(*system).num_particles();
  const double beta = system->thermo_params().beta();
  const double ens_av = std::pow((volume + delta_volume_)/volume, num_particles)*std::exp(-beta*(en_new - en_old))-1.;
  DEBUG("ens_av " << MAX_PRECISION << ens_av);
  get_accumulator()->accumulate(ens_av);
}

std::string GhostTrialVolume::header(const MonteCarlo& mc) const {
  std::stringstream ss;
  ss << "average,block_stdev,";
  for (int index = 0;
       index < static_cast<int>(accumulator().largest_blocks().size());
       ++index) {
    ss << "block" << index << ",";
  }
  ss << std::endl;
  return ss.str();
}

class LogEnsAv : public Formula {
 public:
  double evaluate(const double y) const override { return std::log(y+1.); }
};


double GhostTrialVolume::pressure_(const double ens_av,
    const double beta) const {
  if (delta_volume_ == 0.) {
    return 0.;  // there are no ghost volume changes yet
  }
  return std::log(ens_av + 1.)/beta/delta_volume_;
}

std::string GhostTrialVolume::write(MonteCarlo * mc) {
  std::stringstream ss;
  ss << header(*mc);
  const double beta = mc->system().thermo_params().beta();
  LogEnsAv les;
  const double block_stdev = (delta_volume_ == 0.) ? 0. :
    accumulator().block_stdev(les, 10)/beta/std::abs(delta_volume_);
  ss << pressure_(accumulator().average(), beta) << "," << block_stdev << ",";
  for (double val : accumulator().largest_blocks()) {
    ss << pressure_(val, beta) << ",";
  }
  return ss.str();
}

}  // namespace feasst
