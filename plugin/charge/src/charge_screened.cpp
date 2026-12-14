#include <cmath>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "math/include/table.h"
#include "configuration/include/configuration.h"
#include "configuration/include/model_params.h"
#include "configuration/include/physical_constants.h"
#include "charge/include/charge_screened.h"

namespace feasst {

FEASST_MAPPER(ChargeScreened,);

ChargeScreened::ChargeScreened(argtype * args) {
  class_name_ = "ChargeScreened";
  erfc_table_size_ = integer("erfc_table_size", args, 0);
  const double hs_thres = dble("hard_sphere_threshold", args, 0.2);
  hard_sphere_threshold_sq_ = hs_thres*hs_thres;
}
ChargeScreened::ChargeScreened(argtype args) : ChargeScreened(&args) {
  feasst_check_all_used(args);
}

void ChargeScreened::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(4617, ostr);
  feasst_serialize(alpha_, ostr);
  feasst_serialize(conversion_factor_, ostr);
  feasst_serialize(hard_sphere_threshold_sq_, ostr);
  feasst_serialize(erfc_table_size_, ostr);
  // the table is rebuilt by restore_derived instead of serialized.
  feasst_serialize(static_cast<bool>(erfc_) || has_erfc_, ostr);
}

ChargeScreened::ChargeScreened(std::istream& istr) : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 4617, "ChargeScreened changed in v0.26.0 to not store " <<
    "the erfc table, and checkpoint files of older versions cannot be " <<
    "restarted. Version: " << version);
  feasst_deserialize(&alpha_, istr);
  feasst_deserialize(&conversion_factor_, istr);
  feasst_deserialize(&hard_sphere_threshold_sq_, istr);
  feasst_deserialize(&erfc_table_size_, istr);
  feasst_deserialize(&has_erfc_, istr);
}

double ChargeScreened::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  const double mixed_charge = model_params.select(charge_index()).mixed_values()[type1][type2];
  if (squared_distance < hard_sphere_threshold_sq_) {
    return NEAR_INFINITY;
  } else if (erfc_) {
    const double mixed_max_cutoff = model_params.select(cutoff_index()).mixed_max();
    const double z = squared_distance/mixed_max_cutoff/mixed_max_cutoff;
    const double erffac = erfc_->forward_difference_interpolation(z);
    //const double erffac = erfc_->linear_interpolation(z);
    TRACE("erffac " << erffac);
    TRACE("U " << mixed_charge*conversion_factor_*erffac);
    return mixed_charge*conversion_factor_*erffac;
  } else {
    const double distance = std::sqrt(squared_distance);
    const double en = mixed_charge*conversion_factor_*std::erfc(alpha_*distance)/distance;
    //TRACE("mixed_charge " << mixed_charge);
    //TRACE("conversion_factor_ " << conversion_factor_);
    TRACE("en " << en);
    return en;
  }
}

void ChargeScreened::energies(
    const double * squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * energy) {
  assert_separate_(squared_distance, num, energy);
  // derived classes do not inherit this optimization.
  if (class_name() != "ChargeScreened") {
    ModelTwoBody::energies(squared_distance, num, type1, type2, model_params,
                           energy);
    return;
  }
  // The same operations as energy for each pair, with the parameters and
  // table lookups done once. The hard sphere is applied in a separate loop.
  const double prefactor = model_params.select(charge_index()).mixed_values()
    [type1][type2]*conversion_factor_;
  if (erfc_) {
    const double mixed_max_cutoff =
      model_params.select(cutoff_index()).mixed_max();
    for (int i = 0; i < num; ++i) {
      energy[i] = squared_distance[i]/mixed_max_cutoff/mixed_max_cutoff;
    }
    erfc_->forward_difference_interpolation(energy, num, energy);
    for (int i = 0; i < num; ++i) {
      energy[i] = prefactor*energy[i];
    }
  } else {
    // Distances within the hard sphere, which are replaced below, are
    // increased to avoid infinite or undefined intermediate values.
    for (int i = 0; i < num; ++i) {
      const double r2 = (squared_distance[i] < hard_sphere_threshold_sq_) ?
                        hard_sphere_threshold_sq_ : squared_distance[i];
      const double distance = std::sqrt(r2);
      energy[i] = prefactor*std::erfc(alpha_*distance)/distance;
    }
  }
  for (int i = 0; i < num; ++i) {
    energy[i] = (squared_distance[i] < hard_sphere_threshold_sq_) ?
                NEAR_INFINITY : energy[i];
  }
}

bool ChargeScreened::pair_terms(
    const int type1,
    const int type2,
    const ModelParams& model_params,
    PairTerms * terms) {
  // derived classes do not inherit this optimization.
  if (class_name() != "ChargeScreened") {
    return false;
  }
  *terms = PairTerms();
  terms->coulomb = true;
  terms->coulomb_prefactor = model_params.select(charge_index()).mixed_values()
    [type1][type2]*conversion_factor_;
  terms->coulomb_hard_sphere_squared = hard_sphere_threshold_sq_;
  terms->coulomb_alpha = alpha_;
  terms->coulomb_table = erfc_.get();
  if (erfc_) {
    terms->coulomb_max_cutoff =
      model_params.select(cutoff_index()).mixed_max();
  }
  return true;
}

void ChargeScreened::precompute(Configuration * config, ModelParams * params) {
  Model::precompute(config, params);
  alpha_ = params->property("alpha");
  conversion_factor_ = params->constants().charge_conversion();
  init_erfc_(params->select("cutoff").mixed_max());
}

void ChargeScreened::restore_derived(Configuration * config,
    ModelParams * params) {
  if (has_erfc_ && !erfc_) {
    init_erfc_(params->select("cutoff").mixed_max());
  }
}

void ChargeScreened::init_erfc_(const double cutoff) {
  if (erfc_table_size_ > 0) {
    erfc_ = MakeTable1D({{"num", str(erfc_table_size_)}});
    for (int bin = 0; bin < erfc_->num(); ++bin) {
      const double z = erfc_->bin_value(bin);
      const double x = std::sqrt(z)*cutoff;
      erfc_->set_data(bin, std::erfc(alpha_*x)/x);
      if (bin == 1) {
        ASSERT(x*x < hard_sphere_threshold_sq_,
          "erfc_table_size: " << erfc_table_size_ << " leads to a spacing " <<
          "of the first bin as " << x << ". This is larger than the " <<
          "hard_sphere_threshold: " << std::sqrt(hard_sphere_threshold_sq_) <<
          ". Either increase this threadhold or the table size.");
      }
    }
  }
}

}  // namespace feasst
