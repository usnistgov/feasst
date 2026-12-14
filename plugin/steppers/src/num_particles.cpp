#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/io.h"
#include "configuration/include/select.h"
#include "configuration/include/group.h"
#include "math/include/accumulator.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/num_particles.h"

namespace feasst {

FEASST_MAPPER(NumParticles,);

NumParticles::NumParticles(argtype * args) : Analyze(args) {
  particle_type_name_ = str("particle_type", args, "");
  group_name_ = str("group", args, "");
  ASSERT(particle_type_name_.empty() || group_name_.empty(),
    "NumParticles: both particle_type(" << particle_type_name_ << ") and group("
    << group_name_ << ") cannot be specified at the same time.");
}
NumParticles::NumParticles(argtype args) : NumParticles(&args) {
  feasst_check_all_used(args);
}

std::string NumParticles::header(const MonteCarlo& mc) const {
  std::stringstream ss;
  ss << num_particles().status_header() << std::endl;
  return ss.str();
}

void NumParticles::initialize(MonteCarlo * mc) {
  Analyze::initialize(mc);
  printer(header(*mc), output_file(mc->criteria()));
  if (particle_type_name_.empty()) {
    particle_type_ = -1;
  } else {
    particle_type_ = configuration(mc->system()).particle_name_to_type(particle_type_name_);
  }
  group_ = -1;
  if (!group_name_.empty()) {
    const Configuration& config = configuration(mc->system());
    for (int index = 0; index < config.num_groups(); ++index) {
      if (config.group_select(index).group().has_property(group_name_)) {
        group_ = index;
        break;
      }
    }
    ASSERT(group_ != -1, "NumParticles: there is no group named " <<
      group_name_ << ". The group argument is a name"
      << (str_to_int(group_name_, false) == -1 && group_name_ != "-1" ? "." :
          ", not an index (e.g., use the name given by Configuration::group)."));
  }
}

void NumParticles::update(const MonteCarlo& mc) {
  const Configuration& config = configuration(mc.system());
  DEBUG(particle_type_);
  DEBUG(group_);
  if (particle_type_ == -1) {
    if (group_ == -1) {
      accumulator_->accumulate(config.num_particles(0));
    } else {
      accumulator_->accumulate(config.num_particles(group_));
    }
  } else {
    accumulator_->accumulate(config.num_particles_of_type(particle_type_));
  }
}

std::string NumParticles::write(const MonteCarlo& mc) {
  std::stringstream ss;
  if (rewrite_header()) {
    ss << header(mc);
  }
  ss << num_particles().status() << std::endl;
  DEBUG(ss.str());
  return ss.str();
}

void NumParticles::serialize(std::ostream& ostr) const {
  Stepper::serialize(ostr);
  feasst_serialize_version(958, ostr);
  feasst_serialize(particle_type_, ostr);
  feasst_serialize(particle_type_name_, ostr);
  feasst_serialize(group_name_, ostr);
  feasst_serialize(group_, ostr);
}

NumParticles::NumParticles(std::istream& istr) : Analyze(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 958, "NumParticles changed (group is now a name), so old "
    << "checkpoints cannot be restarted. Unrecognized version: " << version);
  feasst_deserialize(&particle_type_, istr);
  feasst_deserialize(&particle_type_name_, istr);
  feasst_deserialize(&group_name_, istr);
  feasst_deserialize(&group_, istr);

}

}  // namespace feasst
