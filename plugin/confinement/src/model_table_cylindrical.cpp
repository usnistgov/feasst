#include <fstream>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "math/include/constants.h"
#include "math/include/table.h"
#include "shape/include/cylinder.h"
#include "configuration/include/site.h"
#include "configuration/include/configuration.h"
#include "confinement/include/model_table_cartesian_1d.h" // precompute_table1D, radial_table1D_energy
#include "confinement/include/model_table_cylindrical.h"

namespace feasst {

FEASST_MAPPER(ModelTableCylinder1D, argtype({{"radius", "1"},
  {"first_point", "0,0,0"}, {"second_point", "0,0,0"}}));

ModelTableCylinder1D::ModelTableCylinder1D(argtype * args) {
  class_name_ = "ModelTableCylinder1D";
  cylinder_ = std::make_unique<Cylinder>(args);
  table_file_ = str("table_file", args, "");
}
ModelTableCylinder1D::ModelTableCylinder1D(argtype args) : ModelTableCylinder1D(&args) {
  feasst_check_all_used(args);
}
ModelTableCylinder1D::~ModelTableCylinder1D() {}

void ModelTableCylinder1D::precompute(Configuration * config, ModelParams * params) {
  precompute_table1D(*config, table_file_, &tables_);
}

double ModelTableCylinder1D::energy(
    const Position& wrapped_site,
    const Site& site,
    const Configuration& config,
    const ModelParams& model_params) {
  // negative nearest_distance means inside shape (cavity)
  return radial_table1D_energy(-cylinder_->nearest_distance(wrapped_site),
    cylinder_->radius(), site.type(), tables_);
}

void ModelTableCylinder1D::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_(ostr);
  feasst_serialize_version(6324, ostr);
  feasst_serialize(cylinder_, ostr);
  feasst_serialize(tables_, ostr);
}

ModelTableCylinder1D::ModelTableCylinder1D(std::istream& istr) : ModelOneBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 6324 && version <= 6324, "unrecognized verison: " << version);
  feasst_deserialize(cylinder_, istr);
  feasst_deserialize(&tables_, istr);
}

}  // namespace feasst
