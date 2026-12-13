#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "math/include/random.h"
#include "configuration/include/bond.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/rigid_dihedral.h"
#include "system/include/system.h"
#include "monte_carlo/include/tunable.h"
#include "monte_carlo/include/trial_select.h"
#include "cluster/include/perturb_point_reflect.h"

namespace feasst {

PerturbPointReflect::PerturbPointReflect(argtype args) : PerturbMove(&args) {
  class_name_ = "PerturbPointReflect";
  feasst_check_all_used(args);
}

FEASST_MAPPER(PerturbPointReflect,);

void PerturbPointReflect::precompute(TrialSelect * select, System * system) {
  set_tunable_min_and_max(2*NEAR_ZERO,
    0.5*select->configuration(*system).domain().max_side_length());
}

void PerturbPointReflect::update_selection(const Position& reflect,
    TrialSelect * select) {
  Select * reflected = select->get_mobile();
  for (int select_index = 0;
       select_index < reflected->num_particles();
       ++select_index) {
    for (int site = 0;
         site < static_cast<int>(reflected->site_indices(select_index).size());
         ++site) {
      reflected->get_site_position(select_index, site)->reflect(reflect);
    }
  }
}

void PerturbPointReflect::check_mirror_symmetric_(const System& system,
    const TrialSelect& select) const {
  const Configuration& config = select.configuration(system);
  RigidDihedral map;
  for (const int part_index : select.mobile().particle_indices()) {
    const int type = config.select_particle(part_index).type();
    const Particle& unique_type = config.unique_type(type);
    for (int dih = 0; dih < unique_type.num_dihedrals(); ++dih) {
      const Dihedral& dihedral = unique_type.dihedral(dih);
      ASSERT(map.deserialize_map().count(dihedral.model()) == 1,
        dihedral.model() << " not found");
      ASSERT(map.deserialize_map()[dihedral.model()]->is_mirror_symmetric(
        dihedral), "PerturbPointReflect changes the sign of dihedral angles, but "
        << "the energy of " << dihedral.model() << " in particle type " << type
        << " depends on the sign.");
    }
  }
}

void PerturbPointReflect::move(
    const Position& reflect,
    System * system,
    TrialSelect * select) {
  check_mirror_symmetric_(*system, *select);
  update_selection(reflect, select);
  select->get_configuration(system)->update_positions(select->mobile());
}

void PerturbPointReflect::move(const bool is_position_held,
    System * system,
    TrialSelect * select,
    Random * random,
    Acceptance * acceptance) {
  if (is_position_held) return;
  random->position_in_cube(
    system->dimension(),
    tunable().value(),
    &reflect_
  );
  ASSERT(select->mobile().num_particles() == 1, "assumes 1 particle");
  reflect_.add(select->mobile().site_positions()[0][0]);
  DEBUG("max move " << tunable().value());
  ASSERT(tunable().value() > NEAR_ZERO, "tunable(" << tunable().value()
    << ") is too small");
  move(reflect_, system, select);
}

std::shared_ptr<Perturb> PerturbPointReflect::create(std::istream& istr) const {
  return std::make_shared<PerturbPointReflect>(istr);
}

PerturbPointReflect::PerturbPointReflect(std::istream& istr)
  : PerturbMove(istr) {
  ASSERT(class_name_ == "PerturbPointReflect", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(564 == version, "mismatch version: " << version);
}

void PerturbPointReflect::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_perturb_(ostr);
  feasst_serialize_version(564, ostr);
}

}  // namespace feasst
