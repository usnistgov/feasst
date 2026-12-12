#include <algorithm>
#include <cmath>
#include <vector>
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "configuration/include/select.h"
#include "configuration/include/particle.h"
#include "configuration/include/model_params.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "system/include/long_range_corrections.h"

namespace feasst {

FEASST_MAPPER(LongRangeCorrections,);

void LongRangeCorrections::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_visit_model_(ostr);
  feasst_serialize_version(875, ostr);
  feasst_serialize(mie_lambda_r_index_, ostr);
  feasst_serialize(mie_lambda_a_index_, ostr);
}

LongRangeCorrections::LongRangeCorrections(std::istream& istr)
  : VisitModel(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 874 && version <= 875, "version mismatch:" << version);
  if (version >= 875) {
    feasst_deserialize(&mie_lambda_r_index_, istr);
    feasst_deserialize(&mie_lambda_a_index_, istr);
  }
}

void LongRangeCorrections::precompute(Configuration * config, ModelParams * params) {
  VisitModel::precompute(config, params);
  ASSERT(config->domain().dimension() == 3, "LongRangeCorrections assumes 3D");
  mie_lambda_r_index_ = params->index("mie_lambda_r");
  mie_lambda_a_index_ = params->index("mie_lambda_a");
  prefactors_.clear();
  num_types_ = 0;
  // The numbers of sites are counted again.
  particle_counts_.clear();
  particle_count_revisions_.clear();
  in_totals_.clear();
  totals_.clear();
  totals_num_types_ = 0;
  counts_group_ = -1;
}

namespace {

// Add the number of physical sites of each type in the particle.
void add_counts(const Configuration& config, const int part_index,
                const std::vector<int>& site_indices, std::vector<int> * num) {
  for (const int site_index : site_indices) {
    if (config.select_site_is_physical(part_index, site_index)) {
      (*num)[config.select_site_type(part_index, site_index)] += 1;
    }
  }
}

}  // namespace

void LongRangeCorrections::count_particle_(const Configuration& config,
    const Select& group, const int part_index) {
  std::vector<int> * counts = &particle_counts_[part_index];
  if (in_totals_[part_index]) {
    for (int type = 0; type < totals_num_types_; ++type) {
      totals_[type] -= (*counts)[type];
    }
  }
  counts->assign(totals_num_types_, 0);
  in_totals_[part_index] = 0;
  const std::vector<int>& parts = group.particle_indices();
  const auto found = std::find(parts.begin(), parts.end(), part_index);
  if (found != parts.end()) {
    add_counts(config, part_index,
               group.site_indices(static_cast<int>(found - parts.begin())),
               counts);
    for (int type = 0; type < totals_num_types_; ++type) {
      totals_[type] += (*counts)[type];
    }
    in_totals_[part_index] = 1;
  }
  particle_count_revisions_[part_index] =
    config.particle_revision(part_index);
}

void LongRangeCorrections::count_group_(const Configuration& config,
    const int group_index) {
  const int num_types = config.num_site_types();
  const std::vector<uint64_t>& revisions = config.particle_revisions();
  const int num_parts = static_cast<int>(revisions.size());
  const Select& group = config.group_select(group_index);
  bool count_all = group_index != counts_group_ ||
    num_types != totals_num_types_ ||
    num_parts != static_cast<int>(particle_counts_.size());
  // Count the particles that changed since the totals were last updated.
  if (!count_all && config.revision() != totals_revision_) {
    if (config.particles_changed_since(totals_revision_, &changed_)) {
      for (const int part_index : changed_) {
        if (particle_count_revisions_[part_index] != revisions[part_index]) {
          count_particle_(config, group, part_index);
        }
      }
    } else {
      count_all = true;
    }
  }
  if (count_all) {
    counts_group_ = group_index;
    totals_num_types_ = num_types;
    totals_.assign(num_types, 0);
    particle_counts_.assign(num_parts, std::vector<int>(num_types, 0));
    particle_count_revisions_.assign(num_parts, 0);
    in_totals_.assign(num_parts, 0);
    for (int select_index = 0;
         select_index < group.num_particles();
         ++select_index) {
      const int part_index = group.particle_index(select_index);
      std::vector<int> * counts = &particle_counts_[part_index];
      add_counts(config, part_index,
                 group.site_indices(select_index), counts);
      for (int type = 0; type < num_types; ++type) {
        totals_[type] += (*counts)[type];
      }
      in_totals_[part_index] = 1;
    }
    for (int part_index = 0; part_index < num_parts; ++part_index) {
      particle_count_revisions_[part_index] = revisions[part_index];
    }
  }
  totals_revision_ = config.revision();
  num_of_site_type_ = totals_;
}

void LongRangeCorrections::check(const Configuration& config) const {
  VisitModel::check(config);
  if (counts_group_ == -1) {
    return;
  }
  const Select& group = config.group_select(counts_group_);
  for (int select_index = 0;
       select_index < group.num_particles();
       ++select_index) {
    const int part_index = group.particle_index(select_index);
    if (part_index < static_cast<int>(particle_counts_.size()) &&
        particle_count_revisions_[part_index] ==
          config.particle_revision(part_index)) {
      std::vector<int> counts(config.num_site_types(), 0);
      add_counts(config, part_index,
                 group.site_indices(select_index), &counts);
      ASSERT(counts == particle_counts_[part_index], "The stored number of " <<
        "sites of each type of particle: " << part_index << " is not the " <<
        "same as in the Configuration, but the particle has the same " <<
        "revision.");
    }
  }
  // The totals are the sums of the stored numbers.
  std::vector<int> totals(totals_num_types_, 0);
  for (int part_index = 0;
       part_index < static_cast<int>(particle_counts_.size());
       ++part_index) {
    if (in_totals_[part_index]) {
      for (int type = 0; type < totals_num_types_; ++type) {
        totals[type] += particle_counts_[part_index][type];
      }
    }
  }
  ASSERT(totals == totals_, "The total numbers of sites of each type are " <<
    "not the sums of the stored numbers.");
  // If the Configuration did not change, the totals are those of the group.
  if (totals_revision_ == config.revision()) {
    config.num_sites_of_type(group, &totals);
    ASSERT(totals_ == totals, "The total numbers " <<
      "of sites of each type are not those of group: " << counts_group_ <<
      ", but the Configuration has the same revision.");
  }
}

void LongRangeCorrections::prepare_(const Configuration& config,
    const ModelParams& model_params) {
  const int num_types = config.num_site_types();
  if (num_types != num_types_) {
    num_types_ = num_types;
    prefactors_.assign(num_types*num_types, PairPrefactor());
  }
  epsilon_ = &model_params.select(epsilon_index()).mixed_values();
  sigma_ = &model_params.select(sigma_index()).mixed_values();
  cutoff_ = &model_params.select(cutoff_index()).mixed_values();
  if (mie_lambda_r_index_ == -1 || mie_lambda_a_index_ == -1) {
    lambda_r_ = NULL;
    lambda_a_ = NULL;
  } else {
    lambda_r_ = &model_params.select(mie_lambda_r_index_).mixed_values();
    lambda_a_ = &model_params.select(mie_lambda_a_index_).mixed_values();
  }
  volume_ = config.domain().volume();
}

void LongRangeCorrections::compute(
    ModelOneBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  count_group_(*config, group_index);
  config->num_sites_of_type(selection, &select_types_);
  prepare_(*config, model_params);
  double en = 0.;
  double factor = -1;
  if (selection.trial_state() == 3) {
    factor = 1.;
  }
  // The coefficient of a pair of types is zero unless at least one of the
  // types is in the selection and the other is in the group or selection.
  // These pairs are visited in the same order as all pairs, so the sum is
  // the same.
  present_types_.clear();
  selected_types_.clear();
  for (int type = 0; type < config->num_site_types(); ++type) {
    if (num_of_site_type_[type] != 0 || select_types_[type] != 0) {
      present_types_.push_back(type);
    }
    if (select_types_[type] != 0) {
      selected_types_.push_back(type);
    }
  }
  for (const int type1 : present_types_) {
    const double num_type1 = num_of_site_type_[type1];
    const double num_type1_sel = select_types_[type1];
    const std::vector<int>& types2 =
      (select_types_[type1] != 0) ? present_types_ : selected_types_;
    for (const int type2 : types2) {
      const double num_type2 = num_of_site_type_[type2];
      const double num_type2_sel = select_types_[type2];
      en += (num_type1*num_type2_sel +
             num_type1_sel*num_type2 +
             factor*num_type1_sel*num_type2_sel)
        *energy_(type1, type2);
    }
  }
  set_energy(en);
}

void LongRangeCorrections::compute(
    ModelOneBody * model,
    const ModelParams& model_params,
    Configuration * config,
    const int group_index) {
  double en = 0;
  count_group_(*config, group_index);
  prepare_(*config, model_params);
  // Pairs with a type that is not in the group do not contribute.
  present_types_.clear();
  for (int type = 0; type < config->num_site_types(); ++type) {
    if (num_of_site_type_[type] != 0) {
      present_types_.push_back(type);
    }
  }
  // The numbers are multiplied as doubles to avoid integer overflow.
  for (const int type1 : present_types_) {
    const double num_type1 = num_of_site_type_[type1];
    for (const int type2 : present_types_) {
      en += num_type1*num_of_site_type_[type2]*energy_(type1, type2);
    }
  }
  set_energy(en);
}

double LongRangeCorrections::energy_(const int type1, const int type2) {
  const double epsilon = (*epsilon_)[type1][type2];
  const double sigma = (*sigma_)[type1][type2];
  const double cutoff = (*cutoff_)[type1][type2];
  if (std::abs(cutoff) < NEAR_ZERO || std::abs(epsilon) < NEAR_ZERO) {
    return 0;
  }
  PairPrefactor * pair = &prefactors_[type1*num_types_ + type2];
  if (!lambda_r_) {
    if (!pair->valid || pair->epsilon != epsilon || pair->sigma != sigma ||
        pair->cutoff != cutoff) {
      pair->valid = true;
      pair->epsilon = epsilon;
      pair->sigma = sigma;
      pair->cutoff = cutoff;
      pair->prefactor = epsilon*(8./3.)*PI*std::pow(sigma, 3)*
        ((1./3.)*std::pow(sigma/cutoff, 9) - std::pow(sigma/cutoff, 3));
    }
    return pair->prefactor/volume_;
  }
  const double n = (*lambda_r_)[type1][type2];
  const double m = (*lambda_a_)[type1][type2];
  if (!pair->valid || pair->epsilon != epsilon || pair->sigma != sigma ||
      pair->cutoff != cutoff || pair->lambda_r != n || pair->lambda_a != m) {
    pair->valid = true;
    pair->epsilon = epsilon;
    pair->sigma = sigma;
    pair->cutoff = cutoff;
    pair->lambda_r = n;
    pair->lambda_a = m;
    double prefactor = n/(n-m)*std::pow(n/m, m/(n-m));
    prefactor *= 2.*epsilon*PI*std::pow(sigma, 3)/(m-3)*
      (((m-3.)/(n-3.))*std::pow(sigma/cutoff, n-3)
       - std::pow(sigma/cutoff, m-3));
    pair->prefactor = prefactor;
  }
  return pair->prefactor/volume_;
}

}  // namespace feasst
