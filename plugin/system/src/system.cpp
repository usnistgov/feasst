#include <cmath>  // isinf and isnan
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/serialize.h"
#include "configuration/include/domain.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/configuration.h"
#include "system/include/bond_visitor.h"
#include "system/include/thermo_params.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_inner.h"
#include "system/include/system.h"

namespace feasst {

void System::add(std::shared_ptr<Configuration> configuration) {
  // rename configuration to a unique name
  for (auto conf : configurations_) {
    while (configuration->name() == conf->name()) {
      std::string new_name;
      try {
        int index = std::stoi(configuration->name());
        new_name = std::to_string(index + 1);
      } catch (...) {
        new_name = configuration->name() + "-";
      }
      WARN("Renaming Configuration:" << configuration->name() << " to:" <<
        new_name << " to find a unique name for each Configuration.");
      configuration->set_name(new_name);
    }
  }

  configurations_.push_back(configuration);
//  bonds_.push_back(std::make_shared<BondVisitor>());
  unoptimized_.push_back(PotentialFactory());
  optimized_.push_back(PotentialFactory());
}

const Configuration& System::configuration(const int config) const {
  assert_in_bounds(config, num_configurations());
  return *configurations_[config];
}

Configuration* System::get_configuration(const int config) {
  assert_in_bounds(config, num_configurations());
  return configurations_[config].get();
}

int System::dimension(const int config) const {
  const int dim = configurations_[0]->dimension();
  for (auto config : configurations_) {
    ASSERT(dim == config->dimension(), "dimensions of configs do not match");
  }
  return dim;
}

void System::add_to_unoptimized(std::shared_ptr<Potential> potential,
    const int config) {
  unoptimized_[config].add(potential);
  unoptimized_[config].precompute(unoptimized_[config].num() - 1,
                                               configurations_[config].get());
}

void System::set_unoptimized(const int index,
    std::shared_ptr<Potential> potential,
    const int config) {
  unoptimized_[config].set(index, potential);
  unoptimized_[config].precompute(index, configurations_[config].get());
}

void System::add_to_optimized(std::shared_ptr<Potential> potential,
    const int config) {
  is_optimized_ = true;
  optimized_[config].add(potential);
  optimized_[config].precompute(optimized_[config].num() - 1,
                                configurations_[config].get());
}

PotentialFactory * System::reference_(const int index, const int config) {
  ASSERT(index < static_cast<int>(references_[config].size()),
    "An unrecognized reference potential: " << index << " was requested. "
    << "But there are only " << references_[config].size() << " reference potentials. "
    << "Perhaps check if the desired \"RefPotential\" is in the input script.");
  return &references_[config][index];
}

int System::reference_index(const int config, const std::string& name) const {
  const int index = reference_index_(config, name);
  ASSERT(index != num_references(config), "Could not find a RefPotential " <<
    "with the name:" << name << " in config:" << config);
  return index;
}

int System::reference_index_(const int config, const std::string& name) const {
  if (config < static_cast<int>(references_.size())) {
    for (int iref = 0; iref < static_cast<int>(references_[config].size()); ++iref) {
      if (references_[config][iref].user_name() == name) {
        return iref;
      }
    }
  }
  return num_references(config);
}

void System::add_to_reference(std::shared_ptr<Potential> ref, int index,
    std::string name) {
  DEBUG("adding ref with index:"<< index << " and name:" << name);
  ASSERT(!ref->visit_model().inner().is_energy_map(), "RefPotential cannot "
    << "have an EnergyMap, because it is not computed by every trial. "
    << "Use EnergyMap in Potential instead.");
  if (!ref->config().empty()) {
    ref->set_configuration_index(configuration_index(ref->config()));
  }
  const int config = ref->configuration_index();
  if (name.empty()) {
    name = std::to_string(index);
  } else {
    index = reference_index_(config, name);
  }
  DEBUG("index:"<<index<<" name:"<<name<<" config:"<<config);
  if (config == static_cast<int>(references_.size())) {
    references_.push_back(std::vector<PotentialFactory>());
  } else if (index > static_cast<int>(references_.size())) {
    FATAL("Add references in order of the configuration.");
  }
  if (index == static_cast<int>(references_[config].size())) {
    references_[config].push_back(PotentialFactory());
    references_[config].back().set_user_name(name);
  } else if (index > static_cast<int>(references_[config].size())) {
    FATAL("references must be added in order");
  }
  reference_(index, config)->add(ref);
  reference_(index, config)->precompute(reference_(index, config)->num() - 1,
                                        configurations_[config].get());
}

const Potential& System::reference(const int ref,
    const int potential,
    const int config) const {
  ASSERT(ref < static_cast<int>(references_[config].size()), "reference potential: "
    << ref << " >= number of references: " << references_[config].size()
    << ". Double check the reference_index.");
  return references_[config][ref].potential(potential);
}

void System::precompute() {
  for (int config_index = 0; config_index < num_configurations(); ++config_index) {
    Configuration * config = configurations_[config_index].get();
    unoptimized_[config_index].precompute(config);
    if (is_optimized_) {
      optimized_[config_index].precompute(config);
    }
    if (num_references(config_index) > 0) {
      for (PotentialFactory& ref : references_[config_index]) {
        ref.precompute(config);
      }
    }
  }
}

double System::unoptimized_energy(const int config) {
  ASSERT(config < num_configurations(),
    "config: " << config << " >= num_configurations: " << num_configurations());
  const double en = unoptimized_[config].energy(configurations_[config].get());
  ASSERT(!std::isinf(en) && !std::isnan(en),
    "Energy(" << en << ") is infinite or not "
    << "a number. Are particles on top of each other?");
  unoptimized_[config].finalize(configurations_[config]->selection_of_all(),
    configurations_[config].get());
  ref_used_last_ = -1;
  DEBUG("ref_used_last_ " << ref_used_last_);
  //bonds_[config]->compute_all(*configurations_[config]);
  return en; // + bonds_[config]->energy();
}

PotentialFactory * System::potentials_(const int config) {
  if (is_optimized_) {
    return &optimized_[config];
  }
  return &unoptimized_[config];
}

double System::energy(const int config) {
  Configuration * configuration = configurations_[config].get();
  const double en = potentials_(config)->energy(configuration);
  finalize(configuration->selection_of_all(), config);
  ref_used_last_ = -1;
  DEBUG("ref_used_last_ " << ref_used_last_);
  //BondVisitor * bonds = bonds_[config].get();
  //bonds->compute_all(*configuration);
  //DEBUG("bond en " << bonds->energy());
  return en;  // + bonds->energy();
}

double System::perturbed_energy(const Select& select, const int config) {
  ref_used_last_ = -1;
  DEBUG("ref_used_last_ " << ref_used_last_);
  Configuration * configuration = configurations_[config].get();
  double en = potentials_(config)->select_energy(select, configuration);
  ASSERT(!std::isinf(en), "en: " << en << " is inf.");
  ASSERT(!std::isnan(en), "en: " << en << " is nan.");
//  BondVisitor * bonds = bonds_[config].get();
//  bonds->compute_all(select, *configuration);
//  const double bond_en = bonds->energy();
//  DEBUG("bond en " << bonds->energy());
//  ASSERT(!std::isinf(bond_en), "bond_en: " << bond_en << " is inf.");
//  ASSERT(!std::isnan(bond_en), "bond_en: " << bond_en << " is nan.");
  return en;  // + bond_en;
}

double System::reference_energy(const int ref, const int config) {
  ref_used_last_ = ref;
  DEBUG("ref_used_last_ " << ref_used_last_);
  Configuration * configuration = configurations_[config].get();
  const double en = reference_(ref, config)->energy(configuration);
  DEBUG("en " << en);
//  BondVisitor * bonds = bonds_[config].get();
//  bonds->compute_all(*configuration);
//  const double bond_en = bonds->energy();
//  DEBUG("bond_en " << bond_en);
  return en;  // + bond_en;
}

double System::reference_energy(const Select& select,
    const int ref,
    const int config) {
  ref_used_last_ = ref;
  DEBUG("ref_used_last_ " << ref_used_last_);
  ASSERT(ref < num_references(), "Asked for reference: " << ref <<
    ", but there are only " << num_references() << " RefPotentials.");
  Configuration * configuration = configurations_[config].get();
  const double en = reference_(ref, config)->select_energy(select, configuration);
  DEBUG("en " << en);
//  BondVisitor * bonds = bonds_[config].get();
//  bonds->compute_all(select, *configuration);
//  const double bond_en = bonds->energy();
//  DEBUG("bond_en " << bond_en);
  return en;  // + bond_en;
}

void System::serialize(std::ostream& sstr) const {
  feasst_serialize_version(7349, sstr);
  feasst_serialize(configurations_, sstr);
  feasst_serialize(bonds_, sstr);
  feasst_serialize_fstobj(unoptimized_, sstr);
  feasst_serialize_fstobj(optimized_, sstr);
  feasst_serialize(is_optimized_, sstr);
  feasst_serialize_fstobj(references_, sstr);
  feasst_serialize(thermo_params_, sstr);
  feasst_serialize_endcap("System", sstr);
  DEBUG("size: " << sstr.tellp());
}

System::System(std::istream& sstr) {
  const int version = feasst_deserialize_version(sstr);
  ASSERT(version == 7349, "unrecognized version: " << version);
  feasst_deserialize(&configurations_, sstr);
  feasst_deserialize(&bonds_, sstr);
  feasst_deserialize_fstobj(&unoptimized_, sstr);
  feasst_deserialize_fstobj(&optimized_, sstr);
  feasst_deserialize(&is_optimized_, sstr);
  feasst_deserialize_fstobj(&references_, sstr);
  feasst_deserialize(&thermo_params_, sstr);
  feasst_deserialize_endcap("System", sstr);
  restore_derived_();
}

void System::restore_derived_() {
  for (int config_index = 0; config_index < num_configurations(); ++config_index) {
    Configuration * config = configurations_[config_index].get();
    unoptimized_[config_index].restore_derived(config);
    optimized_[config_index].restore_derived(config);
    if (num_references(config_index) > 0) {
      for (PotentialFactory& ref : references_[config_index]) {
        ref.restore_derived(config);
      }
    }
  }
}

const PotentialFactory& System::potentials(const int config) const {
  if (is_optimized_) {
    return optimized_[config];
  }
  return unoptimized_[config];
}

void System::load_cache(const bool load) {
  for (int config = 0; config < num_configurations(); ++config) {
    unoptimized_[config].load_cache(load);
    optimized_[config].load_cache(load);
    if (num_references(config) > 0) {
      for (PotentialFactory& ref : references_[config]) {
        ref.load_cache(load);
      }
    }
  }
}

void System::unload_cache(const System& system) {
  for (int config = 0; config < num_configurations(); ++config) {
    unoptimized_[config].unload_cache(system.unoptimized_[config]);
    optimized_[config].unload_cache(system.optimized_[config]);
    if (num_references(config) > 0) {
      ASSERT(references_[config].size() == system.references_[config].size(),
             "size mismatch");
      for (int iref = 0; iref < static_cast<int>(references_[config].size()); ++iref) {
        references_[config][iref].unload_cache(system.references_[config][iref]);
      }
    }
  }
}

void System::finalize(const Select& select, const int config) {
  DEBUG("finalizing " << select.str() << " in config:" << config);
  if (select.trial_state() == 2) {
    // finalize removal
    configurations_[config]->remove_particles(select);
  }
  unoptimized_[config].finalize(select, configurations_[config].get());
  optimized_[config].finalize(select, configurations_[config].get());
  if (num_references(config) > 0) {
    for (PotentialFactory& ref : references_[config]) {
      ref.finalize(select, configurations_[config].get());
    }
  }
  for (int iconf = 0; iconf < num_configurations(); ++iconf) {
    DEBUG("number particles in conf " << iconf << ": " << configuration(iconf).num_particles());
  }
}

void System::revert(const Select& select, const int config) {
  DEBUG("ref_used_last_ " << ref_used_last_);
  if (ref_used_last_ != -1) {
    references_[config][ref_used_last_].revert(select);
  } else {
    potentials_(config)->revert(select);
  }
}

void System::check(const int config) const {
  // If there are optimized potentials, then only they are computed for each
  // trial, and the unoptimized potentials are computed only for the entire
  // configuration (e.g., by CheckEnergy). Thus, the information that the
  // unoptimized potentials store between trials (e.g., the structure factors
  // of Ewald) is not current, and is not checked.
  if (!is_optimized_) {
    unoptimized_[config].check(*configurations_[config]);
  }
  optimized_[config].check(*configurations_[config]);
  if (num_references(config) > 0) {
    for (const PotentialFactory& ref : references_[config]) {
      ref.check(*configurations_[config]);
    }
  }
}

std::string System::status_header() const {
  std::stringstream ss;
  if (num_configurations() == 1) {
    ss << configuration(0).status_header();
  } else {
    for (int iconf = 0; iconf < num_configurations(); ++iconf) {
      const Configuration& config = *configurations_[iconf];
      ss << config.status_header("_" + config.name());
    }
  }
  ss << ",beta";
  return ss.str();
}

std::string System::status() const {
  std::stringstream ss;
  for (auto config : configurations_) {
    ss << config->status();
  }
  ss << ",";
  if (thermo_params_) {
    ss << thermo_params().beta();
  } else {
    ss << "NaN";
  }
  return ss.str();
}

  // HWH suggest: make perturb a vector, one for each config?
void System::synchronize_(const System& system, const std::vector<std::shared_ptr<Select> >& perturbed) {
  for (int config = 0; config < num_configurations(); ++config) {
    configurations_[config]->synchronize_(system.configuration(config),
      *perturbed[config]);
    unoptimized_[config].synchronize_(system.unoptimized(config), *perturbed[config]);
    optimized_[config].synchronize_(system.optimized(config), *perturbed[config]);
    for (int ref = 0; ref < num_references(config); ++ref) {
      references_[config][ref].synchronize_(system.references()[config][ref], *perturbed[config]);
    }
  }
}

void System::change_volume(const double delta_volume, argtype * args) {
  const int config = integer("configuration", args, 0);
  const int dimen = integer("dimension", args, -1);
  args->insert({"dimension", str(dimen)});
  configurations_[config]->change_volume(delta_volume, args);
  unoptimized_[config].change_volume(delta_volume, dimen, configurations_[config].get());
  optimized_[config].change_volume(delta_volume, dimen, configurations_[config].get());
  if (num_references(config) > 0) {
    for (PotentialFactory& ref : references_[config]) {
      ref.change_volume(delta_volume, dimen, configurations_[config].get());
    }
  }
  delta_volume_previous_ = delta_volume;
  // HWH check cutoff is less than half box
  // HWH or don't change volume at all?
}
void System::change_volume(const double delta_volume, argtype args) {
  change_volume(delta_volume, &args);
  feasst_check_all_used(args);
}

//double System::constrained_volume_change(argtype * args) {
//  change_volume(-delta_volume_previous_, args);
//  return -delta_volume_previous_;
//}
//double System::constrained_volume_change(argtype args) {
//  const double delta_volume = constrained_volume_change(&args);
//  feasst_check_all_used(args);
//  return delta_volume;
//}

int System::num_references(const int config) const {
  if (static_cast<int>(references_.size()) > config) {
    return static_cast<int>(references_[config].size());
  }
  return 0;
}

void System::set(std::shared_ptr<ThermoParams> thermo_params) {
  thermo_params_ = thermo_params;
}

const ThermoParams& System::thermo_params() const {
  ASSERT(thermo_params_, "must set ThermoParams first.");
  return const_cast<ThermoParams&>(*thermo_params_);
}

void System::remove_opt_overlap() {
  for (int config = 0; config < num_configurations(); ++config) {
    unoptimized_[config].remove_opt_overlap();
    optimized_[config].remove_opt_overlap();
    if (num_references(config) > 0) {
      for (PotentialFactory& ref : references_[config]) {
        ref.remove_opt_overlap();
      }
    }
  }
}

const NeighborCriteria& System::neighbor_criteria(const int index,
    const int config) const {
  assert_in_bounds(config, configurations_);
  return configurations_[config]->neighbor_criteria(index);
}

const std::vector<std::shared_ptr<NeighborCriteria> >& System::neighbor_criteria(
    const int config) const {
  assert_in_bounds(config, configurations_);
  return configurations_[config]->neighbor_criteria();
}

NeighborCriteria * System::get_neighbor_criteria(const int index,
                                                 const int config) {
  assert_in_bounds(config, configurations_);
  return configurations_[config]->get_neighbor_criteria(index);
}

double System::total_volume() const {
  double volume = 0.;
  for (auto config : configurations_) {
    volume += config->domain().volume();
  }
  return volume;
}

const ThermoParams * System::thermo_params_ptr_() const {
  return thermo_params_.get();
}

void System::set_beta(const double beta) { thermo_params_->set_beta(beta); }

int System::num_configurations() const {
  return static_cast<int>(configurations_.size());
}

void System::add(std::shared_ptr<NeighborCriteria> neighbor_criteria) {
  ASSERT(num_configurations() > 0,
    "Configuration must be added before NeighborCriteria");
  const std::string& name = neighbor_criteria->config();
  const int config = name.empty() ? 0 : configuration_index(name);
  configurations_[config]->add(neighbor_criteria);
}

double System::initialize(const int config) {
  precompute();
  const double en = unoptimized_energy(config);
  energy(config);
  for (int ref = 0; ref < num_references(config); ++ref) {
    reference_energy(ref, config);
  }
  return en;
}

int System::configuration_index(const std::string& name) const {
  for (int ci = 0; ci < num_configurations(); ++ci) {
    const Configuration& conf = *configurations_[ci];
    if (name == conf.name()) {
      return ci;
    }
  }
  FATAL("Unrecognized Configuration name:" << name);
}

void System::add(std::shared_ptr<Potential> potential) {
  if (!potential->config().empty()) {
    // assign Configuration index based on name
    const int config_index = configuration_index(potential->config());
    ASSERT(config_index >= 0 && config_index < num_configurations(),
      "config_index:" << config_index <<
      " num_configurations:" << num_configurations());
    potential->set_configuration_index(config_index);
  }
  const int config_index = potential->configuration_index();
  ASSERT(config_index >= 0 && config_index < num_configurations(),
      "config_index:" << config_index <<
      " num_configurations:" << num_configurations());
  add_to_unoptimized(potential, config_index);
}

const Configuration& System::configuration(const std::string& name) const {
  return *configurations_[configuration_index(name)];
}

Configuration * System::get_configuration(const std::string& name) {
  return configurations_[configuration_index(name)].get();
}

const PotentialFactory& System::unoptimized(const int config) const {
  assert_in_bounds(config, unoptimized_);
  return unoptimized_[config];
}

const Potential& System::potential(const int index, const int config) const {
  assert_in_bounds(config, unoptimized_);
  return unoptimized_[config].potential(index);
}

Potential * System::get_potential(const int index, const int config) {
  assert_in_bounds(config, unoptimized_);
  return unoptimized_[config].get_potential(index);
}

const PotentialFactory& System::optimized(const int config) const {
  assert_in_bounds(config, optimized_);
  return optimized_[config];
}

System::System(const System&) = default;
System::System(System&&) noexcept = default;
System& System::operator=(const System&) = default;
System& System::operator=(System&&) noexcept = default;
System::~System() {}

}  // namespace feasst
