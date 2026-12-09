#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "monte_carlo/include/trial_select.h"
#include "chain/include/perturb_reptate.h"

namespace feasst {

PerturbReptate::PerturbReptate(argtype args) : PerturbReptate(&args) {
  feasst_check_all_used(args);
}
PerturbReptate::PerturbReptate(argtype * args) : PerturbDistance(args) {
  class_name_ = "PerturbReptate";
}

FEASST_MAPPER(PerturbReptate,);

std::shared_ptr<Perturb> PerturbReptate::create(std::istream& istr) const {
  return std::make_shared<PerturbReptate>(istr);
}

PerturbReptate::PerturbReptate(std::istream& istr)
  : PerturbDistance(istr) {
  ASSERT(class_name_ == "PerturbReptate", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(863 == version, "mismatch version: " << version);
}

void PerturbReptate::serialize_perturb_reptate_(std::ostream& ostr) const {
  serialize_perturb_distance_(ostr);
  feasst_serialize_version(863, ostr);
}

void PerturbReptate::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_perturb_reptate_(ostr);
}

void PerturbReptate::finalize(System * system) {
  //PerturbDistance::finalize(system);
  // HWH could also use revert_select instead of finalize_select?
  const Select& mobile = finalize_select()->mobile();
  const int part_index = mobile.particle_indices()[0];
  const Configuration& const_config = finalize_select()->configuration(*system);
  const Particle& part = const_config.select_particle(part_index);
  Select entire(part_index, const_config.particles());
  Configuration * config = finalize_select()->get_configuration(system);
  if (mobile.site_indices()[0][0] == 0) {
    const int site_type = const_config.select_site_type(part_index, 0);
    for (int site = 1; site < entire.num_sites(); ++site) {
      entire.set_site_position(0, site-1, entire.site_positions()[0][site]);
      entire.set_site_properties(0, site-1, entire.site_properties()[0][site]);
      config->set_site_type(part.type(), site - 1, const_config.select_site_type(part_index, site));
      //config->get_particles_()->get_particle(part_index)->get_site(site-1)->set_cell(
    }
    const_config.select_site_position(part_index, 0,
      entire.get_site_position(0, entire.num_sites()-1));
    entire.set_site_properties(0, entire.num_sites()-1,
      const_config.select_site_properties(part_index, 0));
    config->set_site_type(part.type(), entire.num_sites() - 1, site_type);
  } else {
    const int site_type = const_config.select_site_type(part_index,
      entire.num_sites() - 1);
    for (int site = entire.num_sites() - 1; site >= 1; --site) {
      entire.set_site_position(0, site, entire.site_positions()[0][site - 1]);
      entire.set_site_properties(0, site, entire.site_properties()[0][site - 1]);
      config->set_site_type(part.type(), site, const_config.select_site_type(part_index, site - 1));
    }
    const_config.select_site_position(part_index, part.num_sites()-1,
      entire.get_site_position(0, 0));
    entire.set_site_properties(0, 0,
      const_config.select_site_properties(part_index, part.num_sites()-1));
    config->set_site_type(part.type(), 0, site_type);
  }
  // HWH this may no longer be necessary now that cells aren't in config
  config->update_positions(entire, false);
}

}  // namespace feasst
