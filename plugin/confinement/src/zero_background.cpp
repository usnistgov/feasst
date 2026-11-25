#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "system/include/potential.h"
#include "system/include/system.h"
#include "monte_carlo/include/monte_carlo.h"
#include "confinement/include/background.h"
#include "confinement/include/zero_background.h"

namespace feasst {

ZeroBackground::ZeroBackground(argtype * args) {
  class_name_ = "ZeroBackground";
  config_ = str("config", args, "");
  if (used("configuration_index", *args)) {
    WARN("Deprecated ZeroBackground::configuration_index->config (see Configuration::name)");
    configuration_index_ = integer("configuration_index", args, 0);
  } else {
    if (config_.empty()) {
      config_ = "0";
    }
  }
}
ZeroBackground::ZeroBackground(argtype args) : ZeroBackground(&args) {
  feasst_check_all_used(args);
}

FEASST_MAPPER(ZeroBackground,);

ZeroBackground::ZeroBackground(std::istream& istr) : Action(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 1497 && version <= 1498, "mismatch version: " << version);
  feasst_deserialize(&configuration_index_, istr);
  if (version >= 1498) {
    feasst_deserialize(&config_, istr);
  }
}

void ZeroBackground::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_action_(ostr);
  feasst_serialize_version(1498, ostr);
  feasst_serialize(configuration_index_, ostr);
  feasst_serialize(config_, ostr);
}

void ZeroBackground::run(MonteCarlo * mc) {
  argtype args;
  if (!config_.empty()) {
    configuration_index_ = mc->system().configuration_index(config_);
    args.insert({"config", config_});
  } else {
    args.insert({"configuration_index", str(configuration_index_)});
  }
  DEBUG("args " << str(args));
  const double current_energy = mc->get_system()->energy();
  mc->add(std::make_shared<Potential>(
    MakeBackground({{"constant", str(-current_energy)}}), args));

  // If there are optimized potentials, then also add the background to them.
  // Otherwise, the optimized and unoptimized potentials would not be the same
  // (e.g., as required by CheckEnergy).
  if (mc->system().optimized(configuration_index_).num() > 0) {
    mc->add_to_optimized(std::make_shared<Potential>(
      MakeBackground({{"constant", str(-current_energy)}}), args),
      configuration_index_);
  }
}

}  // namespace feasst
