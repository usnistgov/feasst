#include <cmath>
#include "utils/include/arguments.h"
#include "utils/include/utils.h"
#include "utils/include/serialize_extra.h"
#include "math/include/constants.h"
#include "math/include/utils_math.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "configuration/include/configuration.h"
#include "system/include/rigid_bond.h"
#include "system/include/rigid_angle.h"
#include "system/include/rigid_dihedral.h"
#include "system/include/bond_visitor.h"

namespace feasst {

FEASST_MAPPER(BondVisitor,);

std::map<std::string, std::shared_ptr<BondVisitor> >& BondVisitor::deserialize_map() {
  static std::map<std::string, std::shared_ptr<BondVisitor> >* ans =
     new std::map<std::string, std::shared_ptr<BondVisitor> >();
  return *ans;
}

BondVisitor::BondVisitor(argtype args) {
  verbose_ = boolean("verbose", &args, false);
  if (VERBOSE_LEVEL == 5) verbose_ = true;
  feasst_check_all_used(args);
  bond_ = std::make_shared<RigidBond>();
  angle_ = std::make_shared<RigidAngle>();
  dihedral_ = std::make_shared<RigidDihedral>();
}

void BondVisitor::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_bond_visitor_(ostr);
}

std::shared_ptr<BondVisitor> BondVisitor::create(std::istream& istr) const {
  return std::make_shared<BondVisitor>(istr);
}

std::shared_ptr<BondVisitor> BondVisitor::deserialize(std::istream& istr) {
  return template_deserialize(deserialize_map(), istr,
    // true argument denotes rewinding to reread class name
    // this allows derived class constructor to read class name.
    true);
}

void BondVisitor::serialize_bond_visitor_(std::ostream& ostr) const {
  feasst_serialize_version(303, ostr);
  feasst_serialize(energy_, ostr);
  feasst_serialize(verbose_, ostr);
}

BondVisitor::BondVisitor(std::istream& istr) {
  istr >> class_name_;
  const int version = feasst_deserialize_version(istr);
  ASSERT(303 == version, "mismatch version: " << version);
  feasst_deserialize(&energy_, istr);
  feasst_deserialize(&verbose_, istr);
}

void BondVisitor::compute_two(const Select& selection,
    const Configuration& config) {
  double en = 0.;
  //TRACE(selection.str());
  for (int select_index = 0;
       select_index < selection.num_particles();
       ++select_index) {
    const int part_index = selection.particle_index(select_index);
    const Particle& part = config.select_particle(part_index);
    const Particle& unique_part = config.unique_type(part.type());
    const Particle& part_type = config.particle_type(part.type());
    if (part_type.num_bonds() == 0) continue;
    for (int site0_index : selection.site_indices(select_index)) {
      DEBUG("site0_index " << site0_index);
      for (int site1_index : part_type.bond_neighbors(site0_index)) {
        DEBUG("site1_index " << site1_index);
        if (config.select_site_is_physical(part_index, site1_index)) {
          if (site0_index < site1_index ||
              !find_in_list(site1_index,
                            selection.site_indices(select_index))) {
            config.select_site_position(part_index, site0_index, &r_[0]);
            config.select_site_position(part_index, site1_index, &r_[1]);
            const Position& ri = r_[0];
            const Position& rj = r_[1];
            const Bond& bond_type = part_type.bond(site0_index, site1_index);
            const Bond& bond = unique_part.bond(bond_type.type());
            const auto& models = bond_->deserialize_map();
            const auto model = models.find(bond.model());
            ASSERT(model != models.end(),
              "bond model " << bond.model() << " not recognized.");
            en += model->second->energy(ri, rj, bond);
            if (verbose_) {
              if (std::abs(en) > NEAR_ZERO) {
                TRACE("bond ij " << part_index << " " << bond.site(0) << " "
                  << bond.site(1) << " sq " << ri.squared_distance(rj));
              }
            }
          }
        }
      }
    }
  }
  energy_two_body_ = en;
}

void BondVisitor::compute_three(
    const Select& selection,
    const Configuration& config) {
  TRACE("BondThreeBody of " << selection.str());
  double en = 0.;
  for (int select_index = 0;
       select_index < selection.num_particles();
       ++select_index) {
    const int part_index = selection.particle_index(select_index);
    const Particle& part = config.select_particle(part_index);
    const Particle& part_type = config.particle_type(part.type());
    if (part_type.num_angles() == 0) continue;
    const Particle& unique_part = config.unique_type(part.type());
    for (int site0_index : selection.site_indices(select_index)) {
      DEBUG("site0_index " << site0_index);
      for (const std::vector<int>& ang : part_type.angle_neighbors(site0_index)) {
        const int site1_index = ang[0];
        const int site2_index = ang[1];
        if (config.select_site_is_physical(part_index, site1_index) &&
            config.select_site_is_physical(part_index, site2_index)) {
          /*
             three bodies are defined by sites 0-1-2, which also appear as 2-1-0
             but never 1-0-2, as that would change the angle/vertex.
             Therefore, when avoiding double counts for whole-molecule compute,
             check that site0 < site2, unless site2 isn't in selection.
           */
          if (site0_index < site2_index ||
              !find_in_list(site2_index, selection.site_indices(select_index))) {
            TRACE("sites " << site0_index << " " << site1_index << " " << site2_index);
            config.select_site_position(part_index, site0_index, &r_[0]);
            config.select_site_position(part_index, site1_index, &r_[1]);
            config.select_site_position(part_index, site2_index, &r_[2]);
            const Position * ri = &r_[0];
            const Position * rj = &r_[1];
            const Position * rk = &r_[2];
            const Angle& angle_type = part_type.angle(site0_index,
              site1_index, site2_index);
            const Angle& angle = unique_part.angle(angle_type.type());
            const auto& models = angle_->deserialize_map();
            const auto model = models.find(angle.model());
            ASSERT(model != models.end(),
              "angle model " << angle.model() << " not recognized.");

            // In 2D, angle i-j-k is not the same as k-j-i.
            // angle i-j-k = 2pi - angle k-j-i
            if (ri->dimension() == 2) {
              TRACE("site0 of angle " << angle_type.site(0));
              if (angle_type.site(0) != site0_index) {
                ri = &r_[2];
                rk = &r_[0];
              }
            }
            en += model->second->energy(*ri, *rj, *rk, angle);
            if (verbose_) {
              if (std::abs(en) > NEAR_ZERO) {
                const double ang = rj->vertex_angle_radians(*ri, *rk);
                const double theta0 = degrees_to_radians(angle.property("theta0"));
                TRACE("angle " << part_index << " ijk " << angle.site(0) << " "
                  << angle.site(1) << " " << angle.site(2) << " "
                  << "ri " << ri->str() << " "
                  << "rj " << rj->str() << " "
                  << "rk " << rk->str() << " "
                  << "ang " << ang << " "
                  << "theta0 " << theta0 << " "
                  << "diff " << ang - theta0);
              }
            }
          }
        }
      }
    }
  }
  energy_three_body_ = en;
}

void BondVisitor::compute_four(
    const Select& selection,
    const Configuration& config) {
  double en = 0.;
  for (int select_index = 0;
       select_index < selection.num_particles();
       ++select_index) {
    const int part_index = selection.particle_index(select_index);
    const Particle& part = config.select_particle(part_index);
    const Particle& unique_part = config.unique_type(part.type());
    const Particle& part_type = config.particle_type(part.type());
    if (part_type.num_dihedrals() == 0) continue;
    for (int site0_index : selection.site_indices(select_index)) {
      for (const std::vector<int>& dih : part_type.dihedral_neighbors(site0_index)) {
        const int site1_index = dih[0];
        const int site2_index = dih[1];
        const int site3_index = dih[2];
        if (config.select_site_is_physical(part_index, site1_index) &&
            config.select_site_is_physical(part_index, site2_index) &&
            config.select_site_is_physical(part_index, site3_index)) {
          /*
             four bodies defined by sites 0-1-2-3 also appear as 3-2-1-0,
             but never 0-2-1-3, etc, as that would change the angle.
             Therefore, when avoiding double counts for whole-molecule compute,
             check that site0 < site3, unless site3 isn't in selection.
           */
          if (site0_index < site3_index ||
              !find_in_list(site3_index, selection.site_indices(select_index))) {
            config.select_site_position(part_index, site0_index, &r_[0]);
            config.select_site_position(part_index, site1_index, &r_[1]);
            config.select_site_position(part_index, site2_index, &r_[2]);
            config.select_site_position(part_index, site3_index, &r_[3]);
            const Position& ri = r_[0];
            const Position& rj = r_[1];
            const Position& rk = r_[2];
            const Position& rl = r_[3];
            TRACE("ri " << ri.str());
            TRACE("rj " << rj.str());
            TRACE("rk " << rk.str());
            TRACE("rl " << rl.str());
            const Dihedral& dihedral_type = part_type.dihedral(site0_index, site1_index,
              site2_index, site3_index);
            TRACE("type of dihedral " << dihedral_type.type());
            const Dihedral& dihedral = unique_part.dihedral(dihedral_type.type());
            TRACE("model of dihedral " << dihedral.model());
            const auto& models = dihedral_->deserialize_map();
            const auto model = models.find(dihedral.model());
            ASSERT(model != models.end(),
              "dihedral model " << dihedral.model() << " not recognized.");
            en += model->second->energy(ri, rj, rk, rl, dihedral);
            TRACE("en: " << en << " sites " << site0_index << " " << site1_index << " " << site2_index << " " << site3_index);
            if (verbose_) {
              if (std::abs(en) > NEAR_ZERO) {
                FATAL("not impl");
              }
            }
          }
        }
      }
    }
  }
  energy_four_body_ = en;
}

void BondVisitor::compute_all(const Select& selection,
                              const Configuration& config) {
  compute_two(selection, config);
  compute_three(selection, config);
  compute_four(selection, config);
  energy_ = energy_two_body_ + energy_three_body_ + energy_four_body_;
}

void BondVisitor::compute_all(const Configuration& config,
                              const int group_index) {
  const Select& selection = config.group_select(group_index);
  compute_all(selection, config);
}

void BondVisitor::compute_two(const Configuration& config,
                              const int group_index) {
  const Select& selection = config.group_select(group_index);
  compute_two(selection, config);
}

void BondVisitor::compute_three(const Configuration& config,
                                const int group_index) {
  const Select& selection = config.group_select(group_index);
  compute_three(selection, config);
}

void BondVisitor::compute_four(const Configuration& config,
                               const int group_index) {
  const Select& selection = config.group_select(group_index);
  compute_four(selection, config);
}

}  // namespace feasst
