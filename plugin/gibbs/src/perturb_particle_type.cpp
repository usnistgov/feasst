#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "monte_carlo/include/trial_select.h"
#include "gibbs/include/perturb_particle_type.h"

namespace feasst {

PerturbParticleType::PerturbParticleType(argtype args)
  : PerturbParticleType(&args) {
  feasst_check_all_used(args);
}
PerturbParticleType::PerturbParticleType(argtype * args) : Perturb(args) {
  class_name_ = "PerturbParticleType";
  rotate_.set_tunable_min_and_max(-1 - NEAR_ZERO, -1 + NEAR_ZERO);
  rotate_.set_tunable(-1);
  rotate_.disable_tunable_();
  disable_tunable_();
  type_ = str("type", args);
  //new_particle_type_ = integer("type", args);
}

FEASST_MAPPER(PerturbParticleType, argtype({{"type", "0"}}));

void PerturbParticleType::precompute(TrialSelect * select, System * system) {
  new_particle_type_ = select->configuration(*system).particle_name_to_type(type_);
}

std::shared_ptr<Perturb> PerturbParticleType::create(std::istream& istr) const {
  return std::make_shared<PerturbParticleType>(istr);
}

void PerturbParticleType::perturb(
    System * system,
    TrialSelect * select,
    Random * random,
    const bool is_position_held,
    Acceptance * acceptance) {
  if (is_position_held) {
    select->set_trial_state(0);
    return;
  }
  set_particle_type(select->get_configuration(system), select->mobile(), new_particle_type_);
  old_config_index_ = select->configuration_index();
  const int num_sites = select->mobile().num_sites();
  if (num_sites > 1) {
    DEBUG("rotating because num_sites:" << num_sites << " >1");
    // use particle_type to set the coordinates, and randomly rotate them about the anchor.
    // then set to position of existing anchor
    const Configuration& config = select->configuration(*system);
    const Particle& ref_part = config.particle_type(new_particle_type_);
    ASSERT(num_sites == ref_part.num_sites(), "num sites mismatch");
    ASSERT(select->mobile().num_particles() == 1,
      "Implemented for only one particle if multiple sites.")
    const Position& ref_site_pos_old = select->mobile().site_positions()[0][0];
    //const int part_index = select->mobile().particle_indices()[0];
    const ParticleFactory& types = config.particle_types();
    //if (tmp_pos_.size() == 0) {
    //  tmp_pos_.set_as_origin(ref_site_pos_old.dimension());
    //}
    for (int site = 1; site < num_sites; ++site) {
      types.site_position(new_particle_type_, site, &tmp_pos_);
      for (int dim = 0; dim < tmp_pos_.dimension(); ++dim) {
        tmp_pos_.add_to_coord(dim, -types.site_coord(new_particle_type_, 0, dim));
      }
      tmp_pos_.add(ref_site_pos_old);
      select->get_mobile()->set_site_position(0, site, tmp_pos_);
    }
    rotate_.move(is_position_held, system, select, random, acceptance);
  }
  set_revert_possible(true, select);
  set_finalize_possible(true, select);
  select->set_trial_state(1);
}

void PerturbParticleType::set_particle_type(
    Configuration * config,
    const Select& select,
    const int type) {
  ASSERT(select.num_particles() == 1, "assumes 1 particle: " << select.str() <<
    " or else haven't implemented revert correctly");
  const int particle_index = select.particle_index(0);
  old_particle_type_ = config->select_particle(particle_index).type();
  DEBUG("changing particle type " << old_particle_type_ << " to " << type);
  config->set_particle_type(type, select);
}

void PerturbParticleType::revert(System * system) {
  DEBUG("revert_possible " << revert_possible());
  if (revert_possible()) {
    Configuration* config = system->get_configuration(old_config_index_);
    set_particle_type(config, revert_select()->mobile(), old_particle_type_);
    config->update_positions(revert_select()->mobile_original(),
      // don't wrap if reverting
      false);
    system->revert(revert_select()->mobile(), old_config_index_);
  }
}

void PerturbParticleType::finalize(System * system) {
  DEBUG("finalize_possible " << finalize_possible());
  if (finalize_possible()) {
    //system->finalize(finalize_select()->mobile());
  }
}

std::string PerturbParticleType::status_header() const {
  std::stringstream ss;
  return ss.str();
}

std::string PerturbParticleType::status() const {
  std::stringstream ss;
  return ss.str();
}

PerturbParticleType::PerturbParticleType(std::istream& istr)
  : Perturb(istr) {
  ASSERT(class_name_ == "PerturbParticleType", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 4672 && version <= 4673, "mismatch version: " << version);
  feasst_deserialize(&new_particle_type_, istr);
  if (version >= 4673) {
    feasst_deserialize(&type_, istr);
  }
  feasst_deserialize_fstobj(&rotate_, istr);
}

void PerturbParticleType::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_perturb_(ostr);
  feasst_serialize_version(4673, ostr);
  feasst_serialize(new_particle_type_, ostr);
  feasst_serialize(type_, ostr);
  feasst_serialize_fstobj(rotate_, ostr);
}

}  // namespace feasst
