#include <cmath>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/random.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "monte_carlo/include/trial_select.h"
#include "chain/include/perturb_connector.h"

namespace feasst {

PerturbConnector::PerturbConnector(argtype args) : PerturbConnector(&args) {
  feasst_check_all_used(args);
}
PerturbConnector::PerturbConnector(argtype * args) : PerturbMove(args) {
  class_name_ = "PerturbConnector";
}

FEASST_MAPPER(PerturbConnector,);

std::shared_ptr<Perturb> PerturbConnector::create(std::istream& istr) const {
  return std::make_shared<PerturbConnector>(istr);
}

void PerturbConnector::move(const bool is_position_held,
    System * system,
    TrialSelect * select,
    Random * random,
    Acceptance * acceptance) {
  if (is_position_held) return;
  ASSERT(select->mobile().num_sites() == 1,
    "selection num_sites: " << select->mobile().num_sites());
  ASSERT(select->mobile().site_positions().size() == 1, "requires coordinates");
  DEBUG("num particle positions " << select->mobile().site_positions().size());
  DEBUG("num site positions " << select->mobile().site_positions()[0].size());
  ASSERT(select->anchor().num_sites() == 1, "selection error");
  const Position& anchor = select->anchor_position(0, 0, *system);
  DEBUG("anchor " << anchor.str());
  Position * mobile = select->get_mobile()->get_site_position(0, 0);
  DEBUG("mobile " << mobile->str());
  DEBUG("dist " << mobile->distance(anchor));

  // set mobile to position of selected site in rigid definition in fstprt.
  const Configuration& config = select->configuration(*system);
  const Particle& part = config.select_particle(select->mobile().particle_index(0));
  const int particle_type = part.type();
  DEBUG("particle_type " << particle_type);
  const int site_type = config.select_site_type(
    select->mobile().particle_index(0), select->mobile().site_index(0, 0));
  DEBUG("site_type " << site_type);
  const ParticleFactory& types = config.particle_types();
  const int anchor_site = select->anchor().site_index(0, 0);
  types.site_position(part.type(), select->mobile().site_index(0, 0), mobile);
  DEBUG("fixed mobile " << mobile->str());
  for (int dim = 0; dim < mobile->dimension(); ++dim) {
    mobile->add_to_coord(dim, -types.site_coord(part.type(), anchor_site, dim));
  }
  DEBUG("mobile " << mobile->str());

  // rotate mobile by current eulers in anchor
  Euler euler;
  config.select_site_euler(select->anchor().particle_index(0),
                           select->anchor().site_index(0, 0), &euler);
  DEBUG("euler " << euler.str());
  euler.compute_rotation_matrix(&rot_mat_);
  DEBUG("rot mat " << rot_mat_.str());
  *mobile = rot_mat_.multiply(*mobile);
  DEBUG("mobile after rot " << mobile->str());
  mobile->add(anchor);
  DEBUG("mobile " << mobile->str());

  // update config
  select->get_configuration(system)->update_positions(select->mobile());
}

PerturbConnector::PerturbConnector(std::istream& istr)
  : PerturbMove(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(3798 == version, "mismatch version: " << version);
}

void PerturbConnector::serialize_perturb_connector_(std::ostream& ostr) const {
  serialize_perturb_(ostr);
  feasst_serialize_version(3798, ostr);
}

void PerturbConnector::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_perturb_connector_(ostr);
}

}  // namespace feasst
