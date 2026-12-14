#include <cmath>
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "configuration/include/model_params.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/configuration.h"
#include "charge/include/charge_screened_intra.h"

namespace feasst {

FEASST_MAPPER(ChargeScreenedIntra,);

void ChargeScreenedIntra::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(304, ostr);
  feasst_serialize(alpha_, ostr);
  feasst_serialize(conversion_factor_, ostr);
}

ChargeScreenedIntra::ChargeScreenedIntra(std::istream& istr)
  : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 304, "unrecognized version: " << version);
  feasst_deserialize(&alpha_, istr);
  feasst_deserialize(&conversion_factor_, istr);
}

double ChargeScreenedIntra::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  const double distance = std::sqrt(squared_distance);
  if (std::abs(distance) < NEAR_ZERO) {
    return NEAR_INFINITY;
  }
  const double mixed_charge = model_params.select(charge_index()).mixed_values()[type1][type2];
  return -mixed_charge*conversion_factor_*erf(alpha_*distance)/distance;
}

void ChargeScreenedIntra::precompute(Configuration * config, ModelParams * params) {
  Model::precompute(config, params);
  alpha_ = params->property("alpha");
  conversion_factor_ = params->constants().charge_conversion();
}

}  // namespace feasst
