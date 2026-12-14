#include "utils/include/serialize.h"
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "math/include/random.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/system.h"
#include "system/include/energy_map.h"
#include "cluster/include/select_particle_avb_divalent.h"

namespace feasst {

SelectParticleAVBDivalent::SelectParticleAVBDivalent(argtype args)
  : TrialSelect(&args) {
  class_name_ = "SelectParticleAVBDivalent";
  neighbor_ = integer("neighbor_index", &args, 0);

  // initialize select_mobile_
  argtype mobile_args;
  mobile_args.insert({"load_coordinates", "true"});
  mobile_args.insert({"particle_type", str(particle_type_name())});
  rename_deprecated("SelectParticleAVBDivalent", "site_name", "site", &args);
  rename_deprecated("SelectParticleAVBDivalent", "target_site_name", "target_site", &args);
  mobile_args.insert({"site", str("site", &args, "")});
  mobile_args.insert({"ghost", str("ghost", &args)});
  select_mobile_ = TrialSelectParticle(mobile_args);
  target_site_name_ = str("target_site", &args, "");
  ASSERT(!used("group_index", args), "group not implemented with AVB");
  feasst_check_all_used(args);
}

FEASST_MAPPER(SelectParticleAVBDivalent,
  argtype({{"ghost", "true"}, {"particle_type", "0"}}));

void SelectParticleAVBDivalent::precompute(System * system) {
  TrialSelect::precompute(system);
  select_mobile_.precompute(system);
  const Configuration& config = configuration(*system);
  DEBUG(select_mobile_.particle_type());
  ASSERT(config.particle_type(select_mobile_.particle_type()).num_sites() == 1,
    "AVBDivalent is only implemented for particles with one site, but particle "
    << "type " << particle_type_name() << " has more.");
  get_mobile()->clear();
  get_mobile()->add_site(0, select_mobile_.site());
  get_anchor()->clear();
  get_anchor()->add_site(0, config.site_name_to_index(-1, target_site_name_));
}

bool SelectParticleAVBDivalent::select(const Select& perturbed,
    System * system,
    Random * random,
    TrialSelect * previous_select) {
  const Configuration& config = system->configuration();
  ASSERT(perturbed.num_particles() >= 1, "first stage should have completed.");
  get_anchor()->set_particle(0, perturbed.particle_index(0));
  // Otherwise, neighbors may be of the same type as the anchor.
  const NeighborCriteria& criteria = system->neighbor_criteria(neighbor_, 0);
  ASSERT(criteria.site_type0() != criteria.site_type1(),
    "AVBDivalent requires NeighborCriteria with a different site_type0 and " <<
    "site_type1.");
  if (select_mobile_.is_ghost()) {
    select_mobile_.ghost_particle(
      system->get_configuration(),
      const_cast<const Select*>(&perturbed),
      get_mobile());
  } else {
    // HWH update with configuration_index_
    const NeighborCriteria& neighbor = system->neighbor_criteria(neighbor_, 0);
    map_(*system, neighbor_).neighbors(
      neighbor,
      config,
      anchor().particle_index(0),
      anchor().site_index(0, 0),
      mobile().site_index(0, 0),
      &neighbors_);
    neighbors_.remove(perturbed);
    const int num_neigh = static_cast<int>(neighbors_.num_sites());
    if (num_neigh == 0) return false;
    DEBUG("num neigh " << num_neigh << " : " << neighbors_.str());
    get_mobile()->set_particle(0,
      random->const_element(neighbors_.particle_indices()));
    const double volume_av = neighbor.volume(config.dimension());
    set_probability_(num_neigh/volume_av);
  }
  DEBUG("probability: " << probability());
  DEBUG("mobile: " << mobile().str());
  remove_unphysical_sites(config);
  set_mobile_original(system);
  return true;
}

std::shared_ptr<TrialSelect> SelectParticleAVBDivalent::create(std::istream& istr) const {
  return std::make_shared<SelectParticleAVBDivalent>(istr);
}

SelectParticleAVBDivalent::SelectParticleAVBDivalent(std::istream& istr)
  : TrialSelect(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 2385 && version <= 2386, "mismatch version: " << version);
  feasst_deserialize(&neighbor_, istr);
  feasst_deserialize_fstobj(&select_mobile_, istr);
  if (version >= 2386) {
    feasst_deserialize(&target_site_name_, istr);
  }
}

void SelectParticleAVBDivalent::serialize_select_particle_avb_divalent_(
    std::ostream& ostr) const {
  serialize_trial_select_(ostr);
  feasst_serialize_version(2386, ostr);
  feasst_serialize(neighbor_, ostr);
  feasst_serialize_fstobj(select_mobile_, ostr);
  feasst_serialize(target_site_name_, ostr);
}

void SelectParticleAVBDivalent::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_select_particle_avb_divalent_(ostr);
}

}  // namespace feasst
