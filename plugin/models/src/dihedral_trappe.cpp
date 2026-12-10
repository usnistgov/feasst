#include <cmath>
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "math/include/utils_math.h"
#include "math/include/constants.h"
#include "math/include/random.h"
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

namespace {

struct TraPPEParams {
  double c0, c1, c2, c3;
};

TraPPEParams trappe_params(const Bond& dihedral) {
  return {dihedral.property("c0"), dihedral.property("c1"),
          dihedral.property("c2"), dihedral.property("c3")};
}

double trappe_energy(const double radians, const TraPPEParams& c) {
  const double en = c.c0 + c.c1*(1. + std::cos(radians))
                         + c.c2*(1. - std::cos(2.*radians))
                         + c.c3*(1. + std::cos(3.*radians));
  ASSERT(!std::isnan(en) && !std::isinf(en), "en: " << en << " radians: "
    << radians << " c0 " << c.c0 << " c1 " << c.c1 << " c2 " << c.c2
    << " c3 " << c.c3);
  return en;
}

double trappe_minimum_energy(const TraPPEParams& c) {
  // cos(2x) = 2cos(x)^2 - 1 and cos(3x) = 4cos(x)^3 - 3cos(x)
  return minimum_cubic(c.c0 + c.c1 + 2.*c.c2 + c.c3, c.c1 - 3.*c.c3,
                       -2.*c.c2, 4.*c.c3);
}

}  // namespace

double DihedralTraPPE::energy(const double radians, const Bond& dihedral) const {
  return trappe_energy(radians, trappe_params(dihedral));
}

double DihedralTraPPE::minimum_energy(const Dihedral& dihedral) const {
  return trappe_minimum_energy(trappe_params(dihedral));
}

double DihedralTraPPE::random_dihedral_radians(const Dihedral& dihedral,
    const double beta, const int dimension, Random * random) const {
  ASSERT(dimension == 3, "dihedrals only implemented in 3D");
  const TraPPEParams c = trappe_params(dihedral);
  const double min_energy = trappe_minimum_energy(c);
  int attempt = 0;
  while (attempt < 1e6) {
    const double radians = 2*PI*random->uniform();
    const double en = trappe_energy(radians, c);
    if (random->uniform() < std::exp(-beta*(en - min_energy))) {
      return radians;
    }
    ++attempt;
  }
  FATAL("max attempts reached");
}

}  // namespace feasst
