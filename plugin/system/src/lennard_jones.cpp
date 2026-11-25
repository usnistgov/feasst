#include <algorithm>
#include <cmath>
#include <limits>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "math/include/constants.h"
#include "configuration/include/model_params.h"
#include "system/include/lennard_jones.h"

#if defined(__GNUC__) || defined(__clang__)
  #define FEASST_RESTRICT __restrict__
#elif defined(_MSC_VER)
  #define FEASST_RESTRICT __restrict
#else
  #define FEASST_RESTRICT
#endif

namespace feasst {

FEASST_MAPPER(LennardJones,);

LennardJones::LennardJones(argtype * args) {
  class_name_ = "LennardJones";
  const double thres = dble("hard_sphere_threshold", args, 0.2);
  hard_sphere_threshold_sq_ = thres*thres;
}
LennardJones::LennardJones(argtype args) : LennardJones(&args) {
  feasst_check_all_used(args);
}

void LennardJones::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_lennard_jones_(ostr);
}

void LennardJones::serialize_lennard_jones_(std::ostream& ostr) const {
  serialize_model_(ostr);
  feasst_serialize_version(763, ostr);
  feasst_serialize(hard_sphere_threshold_sq_, ostr);
}

LennardJones::LennardJones(std::istream& istr) : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(763 == version, version);
  feasst_deserialize(&hard_sphere_threshold_sq_, istr);
}

double LennardJones::hard_sphere_threshold() const {
  return std::sqrt(hard_sphere_threshold_sq_);
}

double LennardJones::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  TRACE("squared_distance " << squared_distance);
  TRACE("type1 " << type1);
  TRACE("type2 " << type2);
  const double sigma = model_params.select(sigma_index()).mixed_values()[type1][type2];
  TRACE("sigma " << sigma);
  const double sigma_squared = sigma*sigma;
  if (squared_distance == 0 ||
      squared_distance < hard_sphere_threshold_sq_*sigma_squared) {
    TRACE("near inf");
    return NEAR_INFINITY;
  }
  const double epsilon = model_params.select(epsilon_index()).mixed_values()[type1][type2];
  TRACE("epsilon " << epsilon);
  const double rinv2 = sigma_squared/squared_distance;
  const double rinv6 = rinv2*rinv2*rinv2;
  const double en = 4.*epsilon*rinv6*(rinv6 - 1.);
  TRACE("en " << en);
  return en;
}

void LennardJones::energies(
    const double * squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * energy) {
  assert_separate_(squared_distance, num, energy);
  // derived classes do not inherit this optimization.
  if (class_name() == "LennardJones") {
    energies_lennard_jones_(squared_distance, num, type1, type2, model_params,
                            energy);
  } else {
    ModelTwoBody::energies(squared_distance, num, type1, type2, model_params,
                           energy);
  }
}

void LennardJones::energies_lennard_jones_(
    const double * FEASST_RESTRICT squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * FEASST_RESTRICT energy) const {
  const double sigma =
    model_params.select(sigma_index()).mixed_values()[type1][type2];
  const double sigma_squared = sigma*sigma;
  const double four_epsilon =
    4.*model_params.select(epsilon_index()).mixed_values()[type1][type2];
  const double hard_sphere_squared = hard_sphere_threshold_sq_*sigma_squared;
  // Avoid division by zero. This does not change the squared distance of any
  // pair that is not replaced by the hard sphere.
  const double r2min = std::max(hard_sphere_squared,
                                std::numeric_limits<double>::min());
  // The energy and the hard sphere are in separate loops. In one loop, some
  // compilers (e.g., GCC without -fno-trapping-math) move the division into a
  // branch of the hard sphere condition, and then do not vectorize the loop.
  for (int i = 0; i < num; ++i) {
    const double r2 = squared_distance[i];
    const double rinv2 = sigma_squared/((r2 > r2min) ? r2 : r2min);
    const double rinv6 = rinv2*rinv2*rinv2;
    energy[i] = four_epsilon*rinv6*(rinv6 - 1.);
  }
  for (int i = 0; i < num; ++i) {
    const double r2 = squared_distance[i];
    energy[i] = ((r2 < hard_sphere_squared) | (r2 == 0.)) ?
                NEAR_INFINITY : energy[i];
  }
}

void LennardJones::lennard_jones_terms_(
    const int type1,
    const int type2,
    const ModelParams& model_params,
    PairTerms * terms) const {
  *terms = PairTerms();
  const double sigma =
    model_params.select(sigma_index()).mixed_values()[type1][type2];
  const double sigma_squared = sigma*sigma;
  terms->lj = true;
  terms->lj_sigma_squared = sigma_squared;
  terms->lj_four_epsilon =
    4.*model_params.select(epsilon_index()).mixed_values()[type1][type2];
  terms->lj_hard_sphere_squared = hard_sphere_threshold_sq_*sigma_squared;
}

bool LennardJones::pair_terms(
    const int type1,
    const int type2,
    const ModelParams& model_params,
    PairTerms * terms) {
  // derived classes do not inherit this optimization.
  if (class_name() != "LennardJones") {
    return false;
  }
  lennard_jones_terms_(type1, type2, model_params, terms);
  return true;
}

}  // namespace feasst
