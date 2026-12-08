#include <cmath>
#include "utils/include/serialize.h"
#include "math/include/utils_math.h"
#include "math/include/constants.h"
#include "configuration/include/bond.h"
#include "models/include/dihedral_trappe.h"

namespace feasst {

FEASST_MAPPER(DihedralTraPPE,);

std::shared_ptr<BondFourBody> DihedralTraPPE::create(std::istream& istr) const {
  return std::make_shared<DihedralTraPPE>(istr);
}

DihedralTraPPE::DihedralTraPPE(std::istream& istr) : BondFourBody(istr) {
  // ASSERT(class_name_ == "DihedralTraPPE", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(846 == version, "mismatch version: " << version);
}

void DihedralTraPPE::serialize_dihedral_trappe_(std::ostream& ostr) const {
  serialize_bond_four_body_(ostr);
  feasst_serialize_version(846, ostr);
}

void DihedralTraPPE::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_dihedral_trappe_(ostr);
}

double DihedralTraPPE::energy(const double radians, const Bond& dihedral) const {
  const double c0 = dihedral.property("c0");
  const double c1 = dihedral.property("c1");
  const double c2 = dihedral.property("c2");
  const double c3 = dihedral.property("c3");
  const double en = c0 + c1*(1. + std::cos(radians))
                       + c2*(1. - std::cos(2.*radians))
                       + c3*(1. + std::cos(3.*radians));
  ASSERT(!std::isnan(en) && !std::isinf(en), "en: " << en << " radians: "
    << radians << " c0 " << c0 << " c1 " << c1 << " c2 " << c2 << " c3 " << c3);
  return en;
}

double DihedralTraPPE::minimum_energy(const Dihedral& dihedral) const {
  const double c0 = dihedral.property("c0");
  const double c1 = dihedral.property("c1");
  const double c2 = dihedral.property("c2");
  const double c3 = dihedral.property("c3");
  // cos(2x) = 2cos(x)^2 - 1 and cos(3x) = 4cos(x)^3 - 3cos(x)
  return minimum_cubic(c0 + c1 + 2.*c2 + c3, c1 - 3.*c3, -2.*c2, 4.*c3);
}

}  // namespace feasst
