#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "utils/include/serialize.h"
#include "math/include/utils_math.h"
#include "math/include/constants.h"
#include "configuration/include/bond.h"
#include "models/include/dihedral_periodic.h"

namespace feasst {

// The index is n - 1
static const std::vector<std::string> kNames = {
  "k1", "k2", "k3", "k4", "k5", "k6"};
static const std::vector<std::string> kDeltaNames = {
  "delta1_degrees", "delta2_degrees", "delta3_degrees",
  "delta4_degrees", "delta5_degrees", "delta6_degrees"};

FEASST_MAPPER(DihedralPeriodic,);

std::shared_ptr<BondFourBody> DihedralPeriodic::create(std::istream& istr) const {
  return std::make_shared<DihedralPeriodic>(istr);
}

DihedralPeriodic::DihedralPeriodic(std::istream& istr) : BondFourBody(istr) {
  // ASSERT(class_name_ == "DihedralPeriodic", "name: " << class_name_);
  const int version = feasst_deserialize_version(istr);
  ASSERT(2719 == version, "mismatch version: " << version);
}

void DihedralPeriodic::serialize_dihedral_periodic_(std::ostream& ostr) const {
  serialize_bond_four_body_(ostr);
  feasst_serialize_version(2719, ostr);
}

void DihedralPeriodic::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_dihedral_periodic_(ostr);
}

double DihedralPeriodic::energy(const double radians, const Bond& dihedral) const {
  double en = 0.;
  int num_used = 0;
  for (int index = 0; index < static_cast<int>(kNames.size()); ++index) {
    if (dihedral.has_property(kNames[index])) {
      ++num_used;
      double delta = 0.;
      if (dihedral.has_property(kDeltaNames[index])) {
        ++num_used;
        delta = degrees_to_radians(dihedral.property(kDeltaNames[index]));
      }
      en += dihedral.property(kNames[index])*
        (1. + std::cos((index + 1)*radians - delta));
    }
  }
  ASSERT(num_used > 0 && num_used == dihedral.properties().num(),
    "DihedralPeriodic requires at least one k[n] and only accepts k[n] and "
    << "delta[n]_degrees for n=1 to 6, where each delta[n]_degrees requires "
    << "k[n]. Given: " << dihedral.properties().str());
  ASSERT(!std::isnan(en) && !std::isinf(en), "en: " << en << " radians: "
    << radians << " " << dihedral.properties().str());
  return en;
}

double DihedralPeriodic::minimum_energy(const Dihedral& dihedral) const {
  double min = 0.;
  for (const std::string& name : kNames) {
    if (dihedral.has_property(name)) {
      min += std::min(0., 2.*dihedral.property(name));
    }
  }
  return min;
}

bool DihedralPeriodic::is_mirror_symmetric(const Dihedral& dihedral) const {
  // k[1 + cos(n*phi - delta)] has an odd part of k*sin(n*phi)*sin(delta)
  for (int index = 0; index < static_cast<int>(kNames.size()); ++index) {
    if (dihedral.has_property(kNames[index]) &&
        dihedral.has_property(kDeltaNames[index])) {
      const double delta =
        degrees_to_radians(dihedral.property(kDeltaNames[index]));
      if (dihedral.property(kNames[index]) != 0. &&
          std::abs(std::sin(delta)) > 1e-8) {
        return false;
      }
    }
  }
  return true;
}

}  // namespace feasst
