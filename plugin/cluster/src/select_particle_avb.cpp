#include "utils/include/serialize.h"
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/utils.h"
#include "utils/include/debug.h"
#include "math/include/utils_math.h"
#include "math/include/random.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/system.h"
#include "system/include/energy_map.h"
#include "cluster/include/select_particle_avb.h"

namespace feasst {

SelectParticleAVB::SelectParticleAVB(argtype args) : SelectParticleAVB(&args) {
  feasst_check_all_used(args);
}
SelectParticleAVB::SelectParticleAVB(argtype * args) : TrialSelect(args) {
  class_name_ = "SelectParticleAVB";
  neighbor_ = integer("neighbor_index", args, 0);
  DEBUG("neighbor_ " << neighbor_);
  grand_canonical_ = boolean("grand_canonical", args);
  inside_ = boolean("inside", args, true);
  is_second_target_ = boolean("second_target", args, false);
  if (used("rxnavb", *args)) {
    WARN("SelectParticleAVB::rxnavb was deprecated. Use rxvb.");
    rxvb_ = boolean("rxnavb", args, false);
    ASSERT(!used("rxvb", *args), "Cannot use rxnavb and rxvb together.");
  } else {
    rxvb_ = boolean("rxvb", args, false);
  }
  whole_particle_ = boolean("whole_particle", args, true);
  site_index_name_ = str("site", args, "0");

  // initialize select_target_
  argtype target_args;
  target_args.insert({"load_coordinates", "true"});
  target_args.insert({"particle_type",
                      str("target_particle_type", args, "0")});
  target_args.insert({"site", str("target_site", args, "0")});
  select_target_ = TrialSelectParticle(target_args);

  ASSERT(!used("group_index", *args), "group not implemented with AVB");
}

FEASST_MAPPER(SelectParticleAVB, argtype({{"grand_canonical", "true"}}));

void SelectParticleAVB::precompute(System * system) {
  TrialSelect::precompute(system);

  // initialize select_mobile_
  const Configuration& config = configuration(*system);
  site_index_ = config.site_name_to_index(site_index_name_);
  get_mobile()->clear();
  get_mobile()->add_site(0, site_index_);
  argtype mobile_args;
  mobile_args.insert({"load_coordinates", "true"});
  DEBUG("is_particle_type_set " << is_particle_type_set());
  if (is_particle_type_set()) {
    mobile_args.insert({"particle_type", str(particle_type_name())});
    DEBUG("particle_type " << particle_type_name());
  }
  mobile_args.insert({"site", whole_particle_ ? "-1" : site_index_name_});
  select_mobile_ = TrialSelectParticle(mobile_args);

  for (TrialSelectParticle * select : {&select_target_, &select_mobile_}) {
    select->set_configuration_index(configuration_index());
    select->precompute(system);
  }
  get_anchor()->clear();
  get_anchor()->add_site(0, select_target_.site());
  if (is_second_target_) get_anchor()->add_site(1, select_target_.site());
}

int SelectParticleAVB::pivot_index() const {
  const std::vector<int>& sites = mobile().site_indices(0);
  for (int index = 0; index < static_cast<int>(sites.size()); ++index) {
    if (sites[index] == site_index_) return index;
  }
  FATAL("The AVB site: " << site_index_name_ << " is not in mobile: "
    << mobile().str());
}

bool SelectParticleAVB::select(const Select& perturbed,
    System * system,
    Random * random,
    TrialSelect * previous_select) {
  const Configuration& config = configuration(*system);
  if ( (is_ghost() && (config.num_particles() < 1)) ||
       (!is_ghost() && (config.num_particles() < 2)) ) {
    DEBUG("avb not possible if n=" << config.num_particles() <<
      " and ghost:" << is_ghost());
    return false;
  }
  DEBUG("target sel type: " << select_target_.particle_type());
  const int num = select_target_.random_particle(config, &target_, random);
  DEBUG("num " << num);
  if (num <= 0) {
    DEBUG("avb not possible");
    return false;
  }
  DEBUG("target: " << target_.str());
  DEBUG("target type: " << config.select_particle(target_.particle_index(0)).type());

  // set anchor
  if (is_second_target_) {
    const int num2 = select_target_.random_particle(
      config, &target_, &second_target_, random);
    if (num2 <= 0) return false;
    get_anchor()->set_particle(0, second_target_.particle_index(0));
    get_anchor()->set_particle(1, target_.particle_index(0));
    DEBUG("second_target " << second_target_.str());
  } else {
    get_anchor()->set_particle(0, target_.particle_index(0));
  }
  ASSERT(target_.num_sites() == 1, "Error");
  DEBUG("neighbor_ " << neighbor_);
  const NeighborCriteria& neighbor = system->neighbor_criteria(neighbor_,
    configuration_index());
  map_(*system, neighbor_).neighbors(
    neighbor,
    config,
    target_.particle_index(0),
    target_.site_index(0, 0),
    site_index_,
    &neighbors_);
  const int num_neighbors = static_cast<int>(neighbors_.num_sites());
  DEBUG("neighbors: " << neighbors_.str());
  DEBUG("num_neighbors " << num_neighbors);

  // Initialize mobile
  int num_out = 0.;
  if (!is_ghost() && inside_) {
    DEBUG("inside. num_neighbors: " << num_neighbors);
    if (num_neighbors <= 0) return false;
    if (is_second_target_) {
      if (second_target_.is_overlap(neighbors_)) {
        return false;
      }
    }
    const int pindex = random->const_element(neighbors_.particle_indices());
    if (whole_particle_) {
      const Particle& part = config.select_particle(pindex);
      if (mobile().num_sites() != part.num_sites()) {
        std::vector<int> sites(part.num_sites());
        for (int site = 0; site < part.num_sites(); ++site) {
          sites[site] = site;
        }
        get_mobile()->replace_indices(pindex, sites);
        get_mobile()->resize_positions();
      }
    }
    get_mobile()->set_particle(0, pindex);
    get_mobile()->load_positions(config.particles());
    DEBUG("mobile " << mobile().str());
  } else if (!inside_) {
    // only select that is outside: AVB2 out->in
    DEBUG("outside");
    neighbors_.add(target_); // add target to neighbors to exclude.
    num_out = select_mobile_.random_particle(config,
      &neighbors_,
      get_mobile(),
      random);
    DEBUG("num_out: " << num_out);
    if (num_out == 0) return false;
  }

  // precompute volume terms
  const double volume = config.domain().volume();
  const double volume_av = neighbor.volume(config.dimension());
  DEBUG("volume_av " << volume_av);
  const double volume_out = volume - volume_av;
  ASSERT(volume_out > 0, "AV volume: " << volume_av << " is too large "
    << "for total volume: " << volume);

  bool target_mobile_same_type_ = true;
  if (is_particle_type_set()) {
    if (select_target_.particle_type() != particle_type()) {
      target_mobile_same_type_ = false;
    }
  }

  // Assign the probabilities for acceptance criteria.
  // explicitly consider all valid combinations the following booleans:
  // is_ghost, grand_canoical, inside, second_target and rxvb.
  // There are six valid combinations which represent GCE add, GCE rm,
  // AVB2 in->out, AVB2 out->in, AVB4 in->in, and rxvb.

  if (rxvb_) {
    DEBUG("set_probability rxvb");
    set_probability_(static_cast<double>(num_neighbors));
  } else if (is_ghost() && grand_canonical_ && inside_ && !is_second_target_) {
    DEBUG("set_probability GCE add");
    select_mobile_.ghost_particle(
      get_configuration(system), &empty_, get_mobile());
    DEBUG("num_neighbors " << num_neighbors);
    set_probability_(volume_av/static_cast<double>(num_neighbors + 1));
    DEBUG("target_mobile_same_type_ " << target_mobile_same_type_);
    if (target_mobile_same_type_) {
      DEBUG("prob before: " << probability());
      DEBUG("num " << num);
      // ghost will be added during perturb. Not yet added, so n/(n+1) factor.
      set_probability_(probability()
        *static_cast<double>(num)/static_cast<double>(num + 1));
    }

  } else if (!is_ghost() && grand_canonical_ && inside_ && !is_second_target_) {
    DEBUG("set_probability GCE remove");
    set_probability_(static_cast<double>(num_neighbors)/volume_av);
    if (target_mobile_same_type_) {
      set_probability_(probability()
        *static_cast<double>(num)/static_cast<double>(num - 1));
    }

  } else if (!is_ghost() && !grand_canonical_ && inside_ && !is_second_target_) {
    DEBUG("set_probability AVB2 in->out");
    // compute num_out
    ASSERT(num_out == 0, "num_out from above should be zero");
    int num_tot_tmp;
    if (is_particle_type_set()) {
      num_tot_tmp = config.num_particles_of_type(particle_type());
    } else {
      num_tot_tmp = config.num_particles();
    }
    num_out = num_tot_tmp - num_neighbors;
    if (target_mobile_same_type_) {
      --num_out;
    }
    // ComputeAVB2 will add p_bias term
    set_probability_(static_cast<double>(num_neighbors)
      /static_cast<double>(num_out + 1)
      *volume_out/volume_av);

  } else if (!is_ghost() && !grand_canonical_ && !inside_ && !is_second_target_) {
    DEBUG("set_probability AVB2 out->in");
    // ComputeAVB2 will add p_bias term
    set_probability_(static_cast<double>(num_out)
      /static_cast<double>(num_neighbors + 1)
      *volume_av/volume_out);

  } else if (!is_ghost() && !grand_canonical_ && inside_ && is_second_target_) {
    DEBUG("set_probability AVB4 in->in");
    // obtain the number of neighbors in the second target
    map_(*system, neighbor_).neighbors(
      neighbor,
      config,
      second_target_.particle_index(0),
      second_target_.site_index(0, 0),
      site_index_,
      &neighbors_);
    DEBUG("avb4 neighbors: " << neighbors_.str());
    // If site != target_site, the targets may be neighbors in one order only.
    // Reject both orders, because the reverse move swaps the targets.
    if (find_in_list(target_.particle_index(0),
                     neighbors_.particle_indices())) {
      return false;
    }
    DEBUG("avb4 neighbors in second target: " << neighbors_.num_particles());
    int mobile_not_in_both_targets_ = 1;
    DEBUG("mobile part ind " << mobile().particle_index(0));
    DEBUG("mobile k neighs: " << neighbors_.str());
    DEBUG("mobile: " << mobile().str());
    DEBUG("second_target: " << second_target_.str());
    if (find_in_list(mobile().particle_index(0),
                     neighbors_.particle_indices())) {
      mobile_not_in_both_targets_ = 0;
    }
    DEBUG("mobile_not_in_both_targets_ " << mobile_not_in_both_targets_);
    set_probability_(static_cast<double>(num_neighbors)
      /static_cast<double>(neighbors_.num_particles() +
                           mobile_not_in_both_targets_));

  } else {
    FATAL("unrecognized combination of the is_ghost: " << is_ghost()
      << " grand_canonical: " << grand_canonical_ << " inside: " << inside_
      << " second_target: " << is_second_target_);
  }

  ASSERT(mobile().particle_index(0) != target_.particle_index(0),
    "mobile particle: " << mobile().particle_index(0) <<
    " should not be equal to target: " << target_.particle_index(0));
  DEBUG("probability: " << probability());
  DEBUG("mobile: " << mobile().str());
//  printable_["cluster_size"].accumulate(mobile().num_particles());
  remove_unphysical_sites(config);
  set_mobile_original(system);
  return true;
}

std::shared_ptr<TrialSelect> SelectParticleAVB::create(std::istream& istr) const {
  return std::make_shared<SelectParticleAVB>(istr);
}

SelectParticleAVB::SelectParticleAVB(std::istream& istr)
  : TrialSelect(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 242, "mismatch version: " << version << ". "
    << "SelectParticleAVB changed, and old checkpoints cannot be restarted.");
  feasst_deserialize(&neighbor_, istr);
  feasst_deserialize(&site_index_, istr);
  feasst_deserialize(&site_index_name_, istr);
  feasst_deserialize(&grand_canonical_, istr);
  feasst_deserialize(&inside_, istr);
  feasst_deserialize(&is_second_target_, istr);
  feasst_deserialize(&rxvb_, istr);
  feasst_deserialize(&whole_particle_, istr);
  feasst_deserialize_fstobj(&select_target_, istr);
  feasst_deserialize_fstobj(&select_mobile_, istr);
}

void SelectParticleAVB::serialize_select_particle_avb_(
    std::ostream& ostr) const {
  serialize_trial_select_(ostr);
  feasst_serialize_version(242, ostr);
  feasst_serialize(neighbor_, ostr);
  feasst_serialize(site_index_, ostr);
  feasst_serialize(site_index_name_, ostr);
  feasst_serialize(grand_canonical_, ostr);
  feasst_serialize(inside_, ostr);
  feasst_serialize(is_second_target_, ostr);
  feasst_serialize(rxvb_, ostr);
  feasst_serialize(whole_particle_, ostr);
  feasst_serialize_fstobj(select_target_, ostr);
  feasst_serialize_fstobj(select_mobile_, ostr);
}

void SelectParticleAVB::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_select_particle_avb_(ostr);
}

}  // namespace feasst
