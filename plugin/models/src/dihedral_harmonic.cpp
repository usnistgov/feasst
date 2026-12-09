#include <cmath>
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/utils_math.h"
#include "math/include/constants.h"
#include "configuration/include/bond.h"
#include "models/include/dihedral_harmonic.h"

namespace feasst {

FEASST_MAPPER(DihedralHarmonic,);

std::shared_ptr<BondFourBody> DihedralHarmonic::create(std::istream& istr) const {
  return std::make_shared<DihedralHarmonic>(istr);
}

DihedralHarmonic::DihedralHarmonic(std::istream& istr) : BondFourBody(istr) {
  // ASSERT(class_name_ == "DihedralHarmonic", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(8385 == version, "mismatch version: " << version);
}

void DihedralHarmonic::serialize_dihedral_harmonic_(std::ostream& ostr) const {
  serialize_bond_four_body_(ostr);
  feasst_serialize_version(8385, ostr);
}

void DihedralHarmonic::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_dihedral_harmonic_(ostr);
}

double DihedralHarmonic::energy(const double radians, const Bond& dihedral) const {
  DEBUG("radians " << radians);
  const double equil_radians =
    degrees_to_radians(dihedral.property("equilibrium_degrees"));
  const double k = dihedral.property("k_energy_per_radian_sq");
  const double delta_rad = std::remainder(radians - equil_radians, 2.*PI);
  DEBUG("delta_rad " << delta_rad);
  return k*delta_rad*delta_rad;
}

bool DihedralHarmonic::is_mirror_symmetric(const Dihedral& dihedral) const {
  // only cis (0) and trans (180) are their own mirror image.
  return std::abs(std::sin(degrees_to_radians(
    dihedral.property("equilibrium_degrees")))) < 1e-8;
}

}  // namespace feasst
