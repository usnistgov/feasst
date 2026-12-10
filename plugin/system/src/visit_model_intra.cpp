#include <algorithm>
#include <cmath>
#include <vector>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/utils.h"  // find_in_list
#include "utils/include/debug.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "system/include/model_two_body.h"
#include "system/include/visit_model_inner.h"
#include "system/include/visit_model_intra.h"

namespace feasst {

FEASST_MAPPER(VisitModelIntra,);

VisitModelIntra::VisitModelIntra(argtype * args) : VisitModel(args) {
  class_name_ = "VisitModelIntra";
  set_intra_cut(integer("intra_cut", args, -1));
}
VisitModelIntra::VisitModelIntra(argtype args) : VisitModelIntra(&args) {
  feasst_check_all_used(args);
}

// Remove the excluded sites of the particle, as Select::remove.
void VisitModelIntra::remove_excluded_(const Select& selection,
    const int particle_index, std::vector<int> * sites) {
  const Select * excluded = selection.excluded().get();
  if (!excluded) return;
  for (int index = 0; index < excluded->num_particles(); ++index) {
    if (excluded->particle_index(index) == particle_index) {
      const std::vector<int>& remove = excluded->site_indices(index);
      difference_.resize(sites->size());
      difference_.resize(std::set_difference(sites->begin(), sites->end(),
        remove.begin(), remove.end(), difference_.begin()) - difference_.begin());
      sites->swap(difference_);
    }
  }
}

void VisitModelIntra::compute(
    ModelTwoBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  TRACE("intra particle energy_of_selection");
  ASSERT(group_index == 0,
    "need to implement site1 loop filtering particles by group");
  zero_energy();
  const Domain& domain = config->domain();
  init_relative_(domain);
  VisitModelInner * inner = get_inner_();
  for (int sp1index = 0;
       sp1index < static_cast<int>(selection.particle_indices().size());
       ++sp1index) {
    const int part1_index = selection.particle_index(sp1index);
    TRACE("particle: " << part1_index);
    const Particle& part1 = config->select_particle(part1_index);
    // the first site loop is over all sites in part1 and group_index
    // the second is all sites in selection
    // HWH optimize this

    // here we use excluded to account for chain regrowth, etc.
    // exclude the particles which haven't been grown yet.
    // or exclude particles which will form new bonds (reptate).
    sites1_ = selection.site_indices(sp1index);
    remove_excluded_(selection, part1_index, &sites1_);
    const std::vector<int>& site1_indices = sites1_;
    sites2_.resize(part1.num_sites());
    for (int site = 0; site < part1.num_sites(); ++site) sites2_[site] = site;
    remove_excluded_(selection, part1_index, &sites2_);
    const std::vector<int>& site2_indices = sites2_;
    for (const int site1_index : site1_indices) {
      for (const int site2_index : site2_indices) {
        // if sites in particle selection > 1, attempt the following check.
        // if site2 is in selection, then require site1 < site2
        if (!find_in_list(site2_index, site1_indices) ||
            site1_index < site2_index) {
          bool include = false;
          if (selection.old_bond()) {
            if (site2_index ==
                selection.old_bond()->site_indices()[sp1index][0]) {
              include = true;
            }
          }
          bool exclude = false;
          if (selection.new_bond()) {
            if (site2_index ==
                selection.new_bond()->site_indices()[sp1index][0]) {
              exclude = true;
            }
          }

          // forced exclude takes precedent over forced include
          if ( (include || std::abs(site1_index - site2_index) > intra_cut_) &&
               (!exclude) ) {
            TRACE("sites: " << site1_index << " " << site2_index);
            inner->compute(part1_index, site1_index, part1_index,
              site2_index, config, model_params, model, false, relative_.get(),
              pbc_.get());
          }
        }
      }
    }
  }
  set_energy(inner->energy());
}

VisitModelIntra::VisitModelIntra(std::istream& istr) : VisitModel(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(754 == version, version);
  feasst_deserialize(&intra_cut_, istr);
}

void VisitModelIntra::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_visit_model_(ostr);
  feasst_serialize_version(754, ostr);
  feasst_serialize(intra_cut_, ostr);
}

void VisitModelIntra::compute(
    ModelTwoBody * model,
    const ModelParams& model_params,
    Configuration * config,
    const int group_index) {
  compute(model, model_params, config->selection_of_all(),
          config, group_index);
}

}  // namespace feasst
