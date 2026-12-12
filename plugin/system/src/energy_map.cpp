#include "utils/include/debug.h"
#include "utils/include/serialize_extra.h"
#include "system/include/energy_map.h"

namespace feasst {

std::map<std::string, std::shared_ptr<EnergyMap> >& EnergyMap::deserialize_map() {
  static std::map<std::string, std::shared_ptr<EnergyMap> >* ans =
     new std::map<std::string, std::shared_ptr<EnergyMap> >();
  return *ans;
}

std::shared_ptr<EnergyMap> EnergyMap::deserialize(std::istream& istr) {
  return template_deserialize(deserialize_map(), istr,
    // true argument denotes rewinding to reread class name
    // this allows derived class constructor to read class name.
    true);
}

std::shared_ptr<EnergyMap> EnergyMap::factory(const std::string name,
    argtype * args) {
  return template_factory(deserialize_map(), name, args);
}

void EnergyMap::serialize_energy_map_(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  feasst_serialize_version(946, ostr);
}

EnergyMap::EnergyMap(std::istream& istr) {
  istr >> class_name_;
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 946, "Checkpoints with an EnergyMap from a previous "
    << "version of FEASST are not supported. version: " << version);
}

}  // namespace feasst
