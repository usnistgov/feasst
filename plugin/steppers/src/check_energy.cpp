#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/serialize_extra.h"
#include "math/include/constants.h"
#include "math/include/utils_math.h"
#include "math/include/accumulator.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "system/include/potential.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_inner.h"
#include "system/include/energy_map.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/check_energy.h"

namespace feasst {

FEASST_MAPPER(CheckEnergy,);

CheckEnergy::CheckEnergy(argtype * args) : ModifyUpdateOnly(args) {
  tolerance_ = dble("tolerance", args, 1e-10);
  decimal_places_ = integer("decimal_places", args, -1);
  check_ = MakeCheck();
}
CheckEnergy::CheckEnergy(argtype args) : CheckEnergy(&args) {
  feasst_check_all_used(args);
}

bool CheckEnergy::is_within_tolerance_(const double u1, const double u2) const {
  bool pass = true;
  DEBUG(MAX_PRECISION << "u1 " << u1 << " u2 " << u2);
  if (decimal_places_ > 0) {
    DEBUG("decimal_places_ " << decimal_places_);
    pass = is_equal_within_decimal_places(u1, u2, decimal_places_);
  } else {
    if (std::abs(u1 - u2) > tolerance_) {
      pass = false;
    }
  }
  return pass;
}

std::string CheckEnergy::err_msg_() const {
  std::stringstream ss;
  if (decimal_places_ > 0) {
    ss << "number of decimal places(" << decimal_places_ << "). ";
  } else {
    ss << "tolerance(" << tolerance_ << "). ";
  }
  return ss.str();
}

void CheckEnergy::update(MonteCarlo * mc) {
  Criteria * criteria = mc->get_criteria();
  System * system = mc->get_system();
  check_->update(*mc);
  DEBUG("computing unoptimized energy for check");

  // Copy each EnergyMap before it is computed again from the positions.
  std::vector<std::vector<std::shared_ptr<EnergyMap> > > maps(
    system->num_configurations());
  for (int config = 0; config < system->num_configurations(); ++config) {
    maps[config].resize(system->unoptimized(config).num());
    for (int pot = 0; pot < system->unoptimized(config).num(); ++pot) {
      const VisitModelInner& inner =
        system->potential(pot, config).visit_model().inner();
      if (inner.is_energy_map()) {
        std::stringstream ss;
        inner.energy_map().serialize(ss);
        maps[config][pot] = EnergyMap::deserialize(ss);
      }
    }
  }

  for (int config = 0; config < system->num_configurations(); ++config) {
    DEBUG("config " << config);
    const double energy = system->unoptimized_energy(config);
    // HWH configuration_index_
    const double current_energy = criteria->current_energy(config);
    DEBUG("energy:" << energy << " "
       << "current_energy: " << current_energy << " "
       << "diff: " << energy - current_energy
    );
    // HWH configuration_index_
    accumulator_->accumulate(energy - current_energy);

    // loop over each profile and perform the energy check
    const std::vector<double>& energy_profile = system->unoptimized(config).stored_energy_profile();
    // HWH configuration_index_
    const std::vector<double>& current_energy_profile = criteria->current_energy_profile(config);
    DEBUG("energy_profile " << feasst_str(energy_profile));
    DEBUG("current_energy_profile " << feasst_str(current_energy_profile));
    for (int i = 0; i < static_cast<int>(energy_profile.size()); ++i) {
      ASSERT(is_within_tolerance_(energy_profile[i], current_energy_profile[i]),
        MAX_PRECISION <<
        "Energy check failure. There is a problem with the potentials. " <<
        "The unoptimized energy of potential " << i << " in configuration " <<
        config << " was computed as " <<
        energy_profile[i] << " but the running energy from criteria " <<
        "(the accumulation of a change in energy over a series of steps) is " <<
        current_energy_profile[i] <<
        ". The difference(" << std::abs(energy_profile[i] - current_energy_profile[i]) << ") is " <<
        "greater than the " << err_msg_());
    }
    criteria->set_current_energy_profile(energy_profile, config);

    // perform same energy check for entire system
    ASSERT(is_within_tolerance_(energy, current_energy),
      MAX_PRECISION <<
      "Energy check failure. There is a problem with the potentials. " <<
      "The unoptimized energy of configuration " << config <<
      " was computed as " << energy << " but the running energy from criteria "
      << "(the accumulation of a change in energy over a series of steps) is "
      << current_energy <<
      ". The difference(" << std::abs(energy - current_energy) << ") is " <<
      "greater than the " << err_msg_() << " "
      << system->unoptimized().str());
    criteria->set_current_energy(energy, config);

    // compare the energy of each potential with an unoptimized computation
    double sum = 0.;
    for (int pot = 0; pot < system->unoptimized(config).num(); ++pot) {
      system->get_potential(pot, config)->check_unoptimized(
        system->get_configuration(config), tolerance_, decimal_places_);
      // PotentialFactory::energy does not compute the rest if there is overlap
      sum += energy_profile[pot];
      if (sum >= NEAR_INFINITY/10.) break;
    }
  }

  for (int config = 0; config < system->num_configurations(); ++config) {
    for (int pot = 0; pot < static_cast<int>(maps[config].size()); ++pot) {
      if (maps[config][pot]) {
        maps[config][pot]->is_equal(system->potential(pot, config).visit_model()
          .inner().energy_map());
      }
    }
  }
}

void CheckEnergy::serialize(std::ostream& ostr) const {
  Stepper::serialize(ostr);
  feasst_serialize_version(716, ostr);
  feasst_serialize(tolerance_, ostr);
  feasst_serialize(decimal_places_, ostr);
  feasst_serialize_fstdr(check_, ostr);
}

CheckEnergy::CheckEnergy(std::istream& istr) : ModifyUpdateOnly(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 715 && version <= 716, "version mismatch: " << version);
  feasst_deserialize(&tolerance_, istr);
  if (version >= 716) {
    feasst_deserialize(&decimal_places_, istr);
  }
  feasst_deserialize_fstdr(&check_, istr);
}

}  // namespace feasst
