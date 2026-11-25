#include <cmath>
#include "utils/include/debug.h"
#include "system/include/visit_model.h"
#include "math/include/constants.h"
#include "math/include/table.h"
#include "system/include/model_two_body.h"

namespace feasst {

ModelTwoBody::ModelTwoBody() {}
ModelTwoBody::~ModelTwoBody() {}

double ModelTwoBody::compute(
    const ModelParams& model_params,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, model_params, config, group_index);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const int group_index,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, config, group_index);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const ModelParams& model_params,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, model_params, config, 0);
  return visitor->energy();
}

double ModelTwoBody::compute(
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, config, 0);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const ModelParams& model_params,
    const Select& selection,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, model_params, selection, config, group_index);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const Select& selection,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, selection, config, group_index);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, model_params, selection, config, 0);
  return visitor->energy();
}

double ModelTwoBody::compute(
    const Select& selection,
    Configuration * config,
    VisitModel * visitor) {
  visitor->compute(this, selection, config, 0);
  return visitor->energy();
}

void ModelTwoBody::energies(
    const double * squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * energy) {
  assert_separate_(squared_distance, num, energy);
  for (int i = 0; i < num; ++i) {
    energy[i] = this->energy(squared_distance[i], type1, type2, model_params);
  }
}

double PairTerms::lj_energy(const double squared_distance) const {
  // the same as LennardJones::energy and the derived classes with shifts,
  // which subtract the shifts from NEAR_INFINITY within the hard sphere.
  double en;
  if (squared_distance == 0 || squared_distance < lj_hard_sphere_squared) {
    en = NEAR_INFINITY;
  } else {
    const double rinv2 = lj_sigma_squared/squared_distance;
    const double rinv6 = rinv2*rinv2*rinv2;
    en = lj_four_epsilon*rinv6*(rinv6 - 1.);
  }
  if (lj_force_shift) {
    const double distance = std::sqrt(squared_distance);
    en = en - lj_energy_shift - (distance - lj_cutoff)*lj_force_shift_value;
  } else if (lj_shift) {
    en = en - lj_energy_shift;
  }
  return en;
}

double PairTerms::coulomb_energy(const double squared_distance) const {
  // the same as ChargeScreened::energy
  if (squared_distance < coulomb_hard_sphere_squared) {
    return NEAR_INFINITY;
  } else if (coulomb_table) {
    const double z = squared_distance/coulomb_max_cutoff/coulomb_max_cutoff;
    return coulomb_prefactor*
      coulomb_table->forward_difference_interpolation(z);
  }
  const double distance = std::sqrt(squared_distance);
  return coulomb_prefactor*std::erfc(coulomb_alpha*distance)/distance;
}

double PairTerms::energy(const double squared_distance) const {
  double en = 0.;
  if (lj) {
    en += lj_energy(squared_distance);
  }
  if (coulomb) {
    en += coulomb_energy(squared_distance);
  }
  return en;
}

bool PairTerms::is_same_form(const PairTerms& terms) const {
  return lj == terms.lj && lj_shift == terms.lj_shift &&
    lj_force_shift == terms.lj_force_shift && coulomb == terms.coulomb &&
    coulomb_table == terms.coulomb_table;
}

void ModelTwoBody::assert_separate_(const double * squared_distance,
    const int num, const double * energy) {
  ASSERT(num <= 0 || energy + num <= squared_distance ||
         squared_distance + num <= energy,
    "The arrays of squared distances and energies must not overlap.");
}

}  // namespace feasst
