#include <cmath>
#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "math/include/utils_math.h"
#include "math/include/constants.h"
#include "math/include/position.h"
#include "math/include/table.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "system/include/model_two_body_table.h"
#include "many_body/include/stillinger_weber.h"

namespace feasst {

FEASST_MAPPER(StillingerWeberTwoBody,);

StillingerWeberTwoBody::StillingerWeberTwoBody() {
  class_name_ = "StillingerWeberTwoBody";
}

void StillingerWeberTwoBody::precompute(Configuration * config, ModelParams * params) {
  Model::precompute(config, params);
  a_sw_index_ = params->index("A_sw");
  DEBUG("a_sw_index_ " << a_sw_index_);
  b_sw_index_ = params->index("B_sw");
  DEBUG("b_sw_index_ " << b_sw_index_);
  p_sw_index_ = params->index("P_sw");
  DEBUG("p_sw_index_ " << p_sw_index_);
  q_sw_index_ = params->index("Q_sw");
  DEBUG("q_sw_index_ " << q_sw_index_);
}

double StillingerWeberTwoBody::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  const double cutoff = model_params.select(cutoff_index()).mixed_values()[type1][type2];
  //TRACE("cutoff " << cutoff);
  const double r = std::sqrt(squared_distance);
  //TRACE("r " << r);
  // The energy is zero at and beyond the cutoff, where the exponential is
  // infinite (or nearly), and NEAR_INFINITY at zero distance, where the
  // powers are infinite or undefined.
  if (std::abs(cutoff - r) < NEAR_ZERO || r >= cutoff) {
    return 0.;
  } else if (squared_distance == 0.) {
    return NEAR_INFINITY;
  }
  const double sigma = model_params.select(sigma_index()).mixed_values()[type1][type2];
  //TRACE("sigma " << sigma);
  const double epsilon = model_params.select(epsilon_index()).mixed_values()[type1][type2];
  //TRACE("epsilon " << epsilon);
  const double a_sw = model_params.select(a_sw_index_).mixed_values()[type1][type2];
  //TRACE("a_sw " << a_sw);
  const double b_sw = model_params.select(b_sw_index_).mixed_values()[type1][type2];
  //TRACE("b_sw " << b_sw);
  const double p_sw = model_params.select(p_sw_index_).mixed_values()[type1][type2];
  //TRACE("p_sw " << p_sw);
  const double q_sw = model_params.select(q_sw_index_).mixed_values()[type1][type2];
  //TRACE("q_sw " << q_sw);
  const double sigr = sigma/r;
  const double en = a_sw*epsilon*(b_sw*std::pow(sigr, p_sw) - std::pow(sigr, q_sw))*std::exp(sigma/(r-cutoff));
  TRACE("en " << en);
  return en;
}

void StillingerWeberTwoBody::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(2684, ostr);
  feasst_serialize(a_sw_index_, ostr);
  feasst_serialize(b_sw_index_, ostr);
  feasst_serialize(p_sw_index_, ostr);
  feasst_serialize(q_sw_index_, ostr);
}

StillingerWeberTwoBody::StillingerWeberTwoBody(std::istream& istr) : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 2684, "unrecognized version: " << version);
  feasst_deserialize(&a_sw_index_, istr);
  feasst_deserialize(&b_sw_index_, istr);
  feasst_deserialize(&p_sw_index_, istr);
  feasst_deserialize(&q_sw_index_, istr);
}

FEASST_MAPPER(StillingerWeber, argtype({{"sw_lambda", "1"}, {"sw_theta_degrees", "0.5"}}));

StillingerWeber::StillingerWeber(argtype * args) {
  class_name_ = "StillingerWeber";
  sw_lambda_ = dble("sw_lambda", args, 23.15);
  sw_table_size_ = integer("sw_table_size", args, 0);
  sw_table_hs_ = dble("sw_table_hs", args, 0.5);
  cos_sw_theta_ = std::cos(degrees_to_radians(dble("sw_theta_degrees", args, 109.47)));
  set_two_body(std::make_unique<StillingerWeberTwoBody>());
}
StillingerWeber::StillingerWeber(argtype args) : StillingerWeber(&args) {
  feasst_check_all_used(args);
}
StillingerWeber::~StillingerWeber() {}

void StillingerWeber::precompute(Configuration * config, ModelParams * params) {
  Model::precompute(config, params);
  get_two_body()->precompute(config, params);
  gamma_index_ = params->index("gamma");
  DEBUG("gamma_index_ " << gamma_index_);
  if (sw_table_size_ > 0) {
    tabulated_size_ = sw_table_size_;
    build_tables_(config, params);
    // set table size to zero to prevent recomputing
    sw_table_size_ = 0;
  }
}

void StillingerWeber::restore_derived(Configuration * config,
    ModelParams * params) {
  if (tabulated_size_ > 0 && !get_two_body()) {
    build_tables_(config, params);
  }
}

void StillingerWeber::build_tables_(Configuration * config,
    ModelParams * params) {
  auto two_body = std::make_unique<StillingerWeberTwoBody>();
  two_body->precompute(config, params);
  auto table = std::make_unique<ModelTwoBodyTable>(argtype(
      {{"hard_sphere_threshold", str(sw_table_hs_)}}));
  table->precompute(config, params);
  table->set(*params, tabulated_size_, two_body.get());
  set_two_body(std::move(table));

  // generate 3body table
  const ModelParam& sigma = params->select(sigma_index());
  const ModelParam& cutoff = params->select(cutoff_index());
  const ModelParam& gamma = params->select(gamma_index_);
  const int num = int(tabulated_size_/10);
  exp_g_drc_.resize(params->size());
  for (int type1 = 0; type1 < params->size(); ++type1) {
    exp_g_drc_[type1].resize(params->size());
    for (int type2 = 0; type2 < params->size(); ++type2) {
      Table1D * table = &exp_g_drc_[type1][type2];
      *table = Table1D({{"num", str(num)}});
      const double rc = cutoff.mixed_value(type1, type2);
      const double ga = gamma.mixed_value(type1, type2);
      const double sig = sigma.mixed_value(type1, type2);
      for (int bin = 0; bin < num - 1; ++bin) {
        const double z = table->bin_value(bin);
        const double r = z*rc;
        const double value = std::exp(ga*sig/(r-rc));
        TRACE("value " << value);
        table->set_data(bin, value);
      }
      // hard code zero at cutoff
      table->set_data(num - 1, 0.);
    }
  }
}

void StillingerWeber::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(1678, ostr);
  feasst_serialize(gamma_index_, ostr);
  feasst_serialize(sw_table_size_, ostr);
  feasst_serialize(sw_table_hs_, ostr);
  feasst_serialize(sw_lambda_, ostr);
  feasst_serialize(cos_sw_theta_, ostr);
  // Tables are rebuilt by restore_derived instead of serialized.
  feasst_serialize(tabulated_size_, ostr);
  if (tabulated_size_ == 0) {
    // The two body model is StillingerWeberTwoBody (1), or none (0).
    const ModelTwoBody * two_body = get_two_body();
    int two_body_type = 0;
    if (two_body) {
      ASSERT(two_body->class_name() == "StillingerWeberTwoBody",
        "unrecognized two body model: " << two_body->class_name());
      two_body_type = 1;
    }
    feasst_serialize(two_body_type, ostr);
    if (two_body) {
      two_body->serialize(ostr);
    }
  }
}

StillingerWeber::StillingerWeber(std::istream& istr) : ModelThreeBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version != 1676, "This StillingerWeber was serialized (e.g., in a " <<
    "checkpoint file) by a version of FEASST that did not store all of the " <<
    "parameters, and cannot be restarted.");
  ASSERT(version == 1678, "StillingerWeber changed in v0.26.0 to not store "
    << "tables, and checkpoint files of older versions cannot be restarted. "
    << "Version: " << version);
  feasst_deserialize(&gamma_index_, istr);
  feasst_deserialize(&sw_table_size_, istr);
  feasst_deserialize(&sw_table_hs_, istr);
  feasst_deserialize(&sw_lambda_, istr);
  feasst_deserialize(&cos_sw_theta_, istr);
  feasst_deserialize(&tabulated_size_, istr);
  if (tabulated_size_ == 0) {
    int two_body_type;
    feasst_deserialize(&two_body_type, istr);
    if (two_body_type == 1) {
      set_two_body(std::make_unique<StillingerWeberTwoBody>(istr));
    } else {
      ASSERT(two_body_type == 0,
        "unrecognized two body model: " << two_body_type);
    }
  }
}

double StillingerWeber::energy3body(
    const Position& r12,
    const Position& r13,
    const double squared_distance12,
    const double squared_distance13,
    const int type1,
    const int type2,
    const int type3,
    const ModelParams& model_params) {
  const ModelParam& cutoff = model_params.select(cutoff_index());
  const double cutoff12 = cutoff.mixed_values()[type1][type2];
  const double cutoff13 = cutoff.mixed_values()[type1][type3];
  const double d12 = std::sqrt(squared_distance12);
  const double d13 = std::sqrt(squared_distance13);
  // The radial terms are zero at and beyond the cutoff, where the exponential
  // is infinite or undefined. At zero distance, the angle is undefined (and
  // the two-body energy is NEAR_INFINITY).
  if (d12 >= cutoff12 || d13 >= cutoff13 || d12 == 0. || d13 == 0.) {
    return 0.;
  }
  const double cosa = r12.dot_product(r13)/d12/d13;
  // assume theta and lambda are constant values
  const double dcosa = cosa - cos_sw_theta_;
  // assume epsilon123 is the same as epsilon12
  const double epsilon123 = model_params.select(epsilon_index()).mixed_values()[type1][type2];
  if (exp_g_drc_.size() == 0) {
    const ModelParam& sigma = model_params.select(sigma_index());
    const double sigma12 = sigma.mixed_values()[type1][type2];
    const double sigma13 = sigma.mixed_values()[type1][type3];
    const ModelParam& gamma = model_params.select(gamma_index_);
    const double gamma12 = gamma.mixed_values()[type1][type2];
    const double gamma13 = gamma.mixed_values()[type1][type3];
    const double en = sw_lambda_*epsilon123*dcosa*dcosa*std::exp(gamma12*sigma12/(d12-cutoff12))*std::exp(gamma13*sigma13/(d13-cutoff13));
    return en;
  } else {
    const double exp12 = exp_g_drc_[type1][type2].forward_difference_interpolation(d12/cutoff12);
    TRACE("exp12 " << exp12);
    const double exp13 = exp_g_drc_[type1][type3].forward_difference_interpolation(d13/cutoff13);
    TRACE("exp13 " << exp13);
    const double en = sw_lambda_*epsilon123*dcosa*dcosa*exp12*exp13;
    TRACE("en " << en);
    return en;
  }
}

double StillingerWeber::radial3body(
    const double distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) const {
  const double cutoff =
    model_params.select(cutoff_index()).mixed_values()[type1][type2];
  // As in energy3body, zero at and beyond the cutoff.
  if (distance >= cutoff) {
    return 0.;
  }
  if (exp_g_drc_.size() == 0) {
    const double sigma =
      model_params.select(sigma_index()).mixed_values()[type1][type2];
    const double gamma =
      model_params.select(gamma_index_).mixed_values()[type1][type2];
    return std::exp(gamma*sigma/(distance - cutoff));
  }
  return exp_g_drc_[type1][type2].forward_difference_interpolation(
    distance/cutoff);
}

FEASST_MAPPER_RENAME(AStillingerWeber, A_sw,);

void AStillingerWeber::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(3756, ostr);
}

AStillingerWeber::AStillingerWeber(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 3756, "mismatch version: " << version);
}

double AStillingerWeber::mix_(const double value1, const double value2) {
  return std::sqrt(value1*value2);
}
FEASST_MAPPER_RENAME(BStillingerWeber, B_sw,);

void BStillingerWeber::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(7286, ostr);
}

BStillingerWeber::BStillingerWeber(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 7286, "mismatch version: " << version);
}

double BStillingerWeber::mix_(const double value1, const double value2) {
  return std::sqrt(value1*value2);
}

FEASST_MAPPER_RENAME(PStillingerWeber, P_sw,);

void PStillingerWeber::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(2064, ostr);
}

PStillingerWeber::PStillingerWeber(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 2064, "mismatch version: " << version);
}

double PStillingerWeber::mix_(const double value1, const double value2) {
  return std::sqrt(value1*value2);
}

FEASST_MAPPER_RENAME(QStillingerWeber, Q_sw,);

void QStillingerWeber::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(6067, ostr);
}

QStillingerWeber::QStillingerWeber(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 6067, "mismatch version: " << version);
}

double QStillingerWeber::mix_(const double value1, const double value2) {
  return std::sqrt(value1*value2);
}

}  // namespace feasst
