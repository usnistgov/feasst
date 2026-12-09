#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "system/include/visit_model_inner.h"
#include "system/include/visit_model_cutoff_outer.h"

namespace feasst {

FEASST_MAPPER(VisitModelCutoffOuter,);

VisitModelCutoffOuter::VisitModelCutoffOuter(argtype * args) : VisitModel() {
//VisitModelCutoffOuter::VisitModelCutoffOuter(argtype * args) : VisitModel(args) {
  // HWH: Strange error if using VisitModel constructor.
  class_name_ = "VisitModelCutoffOuter";
  energy_cutoff_ = dble("energy_cutoff", args, -1);
  if (energy_cutoff_ != -1) {
    ASSERT(energy_cutoff_ > 1e10, "energy_cutoff:" << energy_cutoff_ <<
      " should be > 1e10 to avoid any trial with a chance of being accepted.");
  }
}
VisitModelCutoffOuter::VisitModelCutoffOuter(argtype args) : VisitModelCutoffOuter(&args) {
  feasst_check_all_used(args);
}
VisitModelCutoffOuter::VisitModelCutoffOuter(std::shared_ptr<VisitModelInner> inner,
  argtype args) : VisitModelCutoffOuter(args) {
  set_inner(inner);
}

void VisitModelCutoffOuter::compute(
    ModelTwoBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  compute_selection_<true>(model, model_params, selection, config, group_index,
                           energy_cutoff_);
}

VisitModelCutoffOuter::VisitModelCutoffOuter(std::istream& istr) : VisitModel(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(2081 == version, version);
  feasst_deserialize(&energy_cutoff_, istr);
}

void VisitModelCutoffOuter::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_visit_model_(ostr);
  feasst_serialize_version(2081, ostr);
  feasst_serialize(energy_cutoff_, ostr);
}

}  // namespace feasst
