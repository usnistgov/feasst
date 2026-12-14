#include <cmath>
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "charge/include/coulomb.h"

namespace feasst {

FEASST_MAPPER(Coulomb,);

void Coulomb::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(1634, ostr);
  feasst_serialize(conversion_factor_, ostr);
}

Coulomb::Coulomb(std::istream& istr) : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 1634, "unrecognized version: " << version);
  feasst_deserialize(&conversion_factor_, istr);
}

double Coulomb::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  const double distance = std::sqrt(squared_distance);
  TRACE("distance " << distance);
  if (std::abs(distance) < NEAR_ZERO) {
    TRACE("near inf");
    return NEAR_INFINITY;
  }
  const double mixed_charge = model_params.select(charge_index()).mixed_values()[type1][type2];
  //TRACE("mixed_charge " << mixed_charge);
  //TRACE("conversion_factor_ " << conversion_factor_);
  return mixed_charge*conversion_factor_/distance;
}

void Coulomb::precompute(Configuration * config, ModelParams * params) {
  Model::precompute(config, params);
  conversion_factor_ = params->constants().charge_conversion();
}

}  // namespace feasst
