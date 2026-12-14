#include <string>
#include <memory>
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/serialize_extra.h"
#include "math/include/random.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/system.h"
#include "monte_carlo/include/tunable.h"
#include "monte_carlo/include/perturb.h"
#include "monte_carlo/include/trial_select.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/trial_compute.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/acceptance.h"
#include "monte_carlo/include/trial.h"

namespace feasst {

FEASST_MAPPER(Trial,);

std::vector<std::string> parse_number_fraction_exclude_type_(argtype * args) {
  std::vector<std::string> types;
  std::string start;
  start.assign("number_fraction_exclude_type");
  if (used(start, *args)) {
    types = split(str(start, args), ',');
  } else {
    int index = 0;
    std::stringstream key;
    key << start << index;
    if (used(key.str(), *args)) {
      WARN("Deprecated Trial::number_fraction_exclude_type[i]->" <<
           "number_fraction_exclude_type (comma-separated names)");
    }
    while (used(key.str(), *args)) {
      types.push_back(str(key.str(), args));
      ++index;
      ASSERT(index < 1e8, "index(" << index << ") is very high. Infinite loop?");
      key.str("");
      key << start << index;
    }
  }
  return types;
}

Trial::Trial(argtype * args) {
  set_finalize_delayed();
  data_.get_dble_1D()->resize(1);
  data_.get_int64_1D()->resize(3);
  *get_weight_() = dble("weight", args, 1);
  weight_per_number_fraction_ = dble("weight_per_number_fraction", args, -1);
  number_fraction_exclude_type_ = parse_number_fraction_exclude_type_(args);
  reset_stats();
  print_num_accepted_ = boolean("print_num_accepted", args, false);
  write_weights_ = boolean("write_weights", args, false);
}
Trial::Trial(argtype args) : Trial(&args) {
  feasst_check_all_used(args);
}

void Trial::add_stage(
  std::shared_ptr<TrialSelect> select,
  std::shared_ptr<Perturb> perturb,
  argtype * stage_args) {
  auto stage = std::make_shared<TrialStage>(stage_args);
  stage->set(select);
  stage->set(perturb);
  add_stage(stage);
}

void Trial::add_stage(std::shared_ptr<TrialSelect> select,
                      std::shared_ptr<Perturb> perturb) {
  argtype empty_args;
  add_stage(select, perturb, &empty_args);
}

void Trial::set(const int index, std::shared_ptr<TrialStage> stage) {
  stages_[index] = stage;
  stages_ptr_[index] = stage.get();
}

void Trial::reset_stats() {
  DEBUG("reset_stats");
  *num_attempts_() = 0;
  *num_success_() = 0;
  *num_auto_reject_() = 0;
}

std::string Trial::name_or_description() const {
  if (class_name_ != "Trial") {
    return class_name_;
  }
  return description();
}

std::string Trial::status_header() const {
  std::stringstream ss;
  ss << "," << name_or_description();
  for (const TrialStage * stage : stages_ptr_) {
    ss << stage->status_header();
  }
  if (print_num_accepted_) {
    ss << ",num_accepted";
  }
  return ss.str();
}

std::string Trial::status() const {
  std::stringstream ss;
  ss << "," << acceptance();
  for (const TrialStage * stage : stages_ptr_) {
    ss << stage->status();
  }
  if (print_num_accepted_) {
    ss << "," << num_success();
  }
  return ss.str();
}

void Trial::tune() {
  int num_real_attempts = num_attempts() - num_auto_reject();
  DEBUG("num " << num_attempts());
  DEBUG("num_auto_rej " << num_auto_reject());
  DEBUG("num_real " << num_real_attempts);
  if (num_real_attempts > 0) {
    for (auto stage : stages_) stage->tune(acceptance());
    reset_stats();
  }
}

void Trial::precompute(Criteria * criteria, System * system) {
  if (!acceptance_) {
    acceptance_ = std::make_shared<Acceptance>(class_name());
  }
  for (std::shared_ptr<TrialStage> stage : stages_) {
    stage->precompute(system);
  }
  number_fraction_exclude_type_index_.clear();
  for (const std::string& name : number_fraction_exclude_type_) {
    if (name == "-1") continue;  // the old default
    ASSERT(num_stages() > 0, "number_fraction_exclude_type requires a stage");
    const Configuration& config = stage(0).select().configuration(*system);
    int type = -1;
    for (int ptype = 0; ptype < config.num_particle_types(); ++ptype) {
      if (config.particle_type_to_name(ptype) == name) type = ptype;
    }
    if (type == -1) {
      type = str_to_int(name, false);
      ASSERT(type >= 0 && type < config.num_particle_types(),
        "number_fraction_exclude_type: no particle type named " << name);
      WARN("Deprecated number_fraction_exclude_type index:" << name <<
           ". Use the name:" << config.particle_type_to_name(type));
    }
    number_fraction_exclude_type_index_.push_back(type);
  }
}

void Trial::revert(System * system, Criteria * criteria) {
  for (int index = num_stages() - 1; index >= 0; --index) {
    stages_[index]->revert(system);
  }
  for (int config = 0; config < system->num_configurations(); ++config) {
    system->revert(acceptance_->perturbed(config), config);
  }
}

void Trial::revert(const int index,
    const bool accepted,
    const bool auto_rejected,
    System * system,
    Criteria * criteria) {
  if (accepted) {
    revert(system, criteria);
    decrement_num_success_();
  }
  //ASSERT(!auto_rejected, "er");
  DEBUG("auto_rejected " << auto_rejected);
  if (auto_rejected) *num_auto_reject_() -= 1;
  decrement_num_attempts_();
}

void Trial::finalize(System * system, Criteria * criteria) {
  DEBUG("finalizing");
  for (int index = num_stages() - 1; index >= 0; --index) {
    stages_[index]->finalize(system);
  }
  DEBUG("finalize perturbed. Num configs? " << acceptance_->num_configurations());
  for (int iconf = 0; iconf < acceptance_->num_configurations(); ++iconf) {
    DEBUG("iconf:" << iconf << " updated? " << acceptance_->updated(iconf));
    if (acceptance_->updated(iconf) == 1) {
      system->finalize(acceptance_->perturbed(iconf), iconf);
    }
  }
  DEBUG("done finalizing perturbed");
  criteria->finalize(*acceptance_);
}

bool Trial::attempt(Criteria * criteria, System * system, Random * random) {
  DEBUG("**********************************************************");
  DEBUG("* " << class_name() << " " << description() << " attempt " << num_attempts() << " *");
  DEBUG("**********************************************************");
  DEBUG("config index: " << stages_[0]->trial_select().configuration_index());
  for (int iconf = 0; iconf < system->num_configurations(); ++iconf) {
    DEBUG("config " << iconf);
    const Configuration& config = system->configuration(iconf);
    DEBUG("num particles: " << config.num_particles());
    DEBUG("num ghosts: " << config.particles().num() -
                           config.num_particles());
    DEBUG("volume " << config.domain().volume());
    //DEBUG("existing: " << config.group_select(0).str());
    DEBUG("num of type 0: " << config.num_particles_of_type(0));
    DEBUG("current_energy: " << criteria->current_energy(iconf));
    //DEBUG("all: " << system->configuration(iconf).selection_of_all().str());
  }
  increment_num_attempts();
  if (!acceptance_) {
    acceptance_ = std::make_shared<Acceptance>(class_name());
  }
  acceptance_->reset();
  criteria->before_attempt(*system);
  before_select(acceptance_.get(), criteria);

  // Perform selections. If one selection fails, do not continue selecting.
  //for (TrialStage * stage : stages_ptr_) {
  TrialSelect * previous_select = NULL;
  for (int stg = 0; stg < num_stages(); ++stg) {
    TrialStage * stage = stages_ptr_[stg];
    stage->before_select();
    if (stg > 0) {
      previous_select = stages_ptr_[stg - 1]->get_trial_select();
    }
    if (!acceptance_->reject()) {
      stage->select(system, acceptance_.get(), random, previous_select);
    }
  }
  if (acceptance_->reject()) {
    DEBUG("auto rejected at selection");
  } else {
    for (TrialStage * stage : stages_ptr_) {
      stage->set_mobile_physical(false, system);
    }
    compute_->perturb_and_acceptance(
      criteria, system, acceptance_.get(), &stages_ptr_, random);
  }
  DEBUG("num attempts: " << num_attempts());
  if (acceptance_->reject()) {
    DEBUG("auto reject");
    *num_auto_reject_() += 1;
  }
  if (criteria->is_accepted(*system, acceptance_.get(), random)) {
    DEBUG("accepted");
    increment_num_success_();
    DEBUG("is_finalize_delayed_ " << is_finalize_delayed_);
    if (!is_finalize_delayed_) {
      finalize(system, criteria);
    }
    return true;
  } else {
    DEBUG("rejected");
    revert(system, criteria);
    if (!is_finalize_delayed_) {
      criteria->revert(*acceptance_);
    }
    return false;
  }
}

std::map<std::string, std::shared_ptr<Trial> >& Trial::deserialize_map() {
  static std::map<std::string, std::shared_ptr<Trial> >* ans =
     new std::map<std::string, std::shared_ptr<Trial> >();
  return *ans;
}

void Trial::serialize(std::ostream& ostr) const {
  ostr << class_name() << " ";
  serialize_trial_(ostr);
}

std::shared_ptr<Trial> Trial::create(std::istream& istr) const {
  return std::make_shared<Trial>(istr);
}

std::shared_ptr<Trial> Trial::create(argtype * args) const {
  FATAL("not implemented");
}

std::shared_ptr<Trial> Trial::deserialize(std::istream& istr) {
  return template_deserialize(deserialize_map(), istr,
    // true argument denotes rewinding to reread class name
    // this allows derived class constructor to read class name.
    true);
}

std::shared_ptr<Trial> Trial::factory(const std::string name, argtype * args) {
  return template_factory(deserialize_map(), name, args);
}

void Trial::refresh_stages_ptr_() {
  const int num = static_cast<int>(stages_.size());
  stages_ptr_.resize(num);
  for (int i = 0; i < num; ++i) {
    stages_ptr_[i] = stages_[i].get();
  }
}

bool Trial::is_equal(const Trial& trial) const {
  if (num_attempts() != trial.num_attempts()) {
    DEBUG("unequal number of attempts:" << num_attempts() << " "
      << trial.num_attempts());
    return false;
  }
  if (num_success() != trial.num_success()) {
    DEBUG("unequal number of success:" << num_success() << " "
      << trial.num_success());
    return false;
  }
  if (weight_per_number_fraction_ != trial.weight_per_number_fraction_) {
    DEBUG("unequal weight_per_number_fraction:" << weight_per_number_fraction_ << " " <<
          trial.weight_per_number_fraction_);
    return false;
  }
  for (int index = 0; index < static_cast<int>(number_fraction_exclude_type_.size()); ++index) {
    if (number_fraction_exclude_type_[index] != trial.number_fraction_exclude_type_[index]) {
      DEBUG("unequal number_fraction_exclude_type["<<index<<"]:" <<
        number_fraction_exclude_type_[index] << " " <<
        trial.number_fraction_exclude_type_[index]);
      return false;
    }
  }
  if (num_stages() > 0) {
    if (!stages_[0]->perturb().tunable().is_equal(
        trial.stages_[0]->perturb().tunable())) {
      DEBUG("unequal tunable");
      return false;
    }
  }
  return true;
}

void Trial::serialize_trial_(std::ostream& ostr) const {
  feasst_serialize_version(575, ostr);
  feasst_serialize(stages_, ostr);
  // desererialize: refresh stages_ptr_
  feasst_serialize_fstdr(compute_, ostr);
  //feasst_serialize(weight_, ostr);
  feasst_serialize(weight_per_number_fraction_, ostr);
  feasst_serialize(number_fraction_exclude_type_, ostr);
  feasst_serialize(number_fraction_exclude_type_index_, ostr);
  feasst_serialize(description_, ostr);
  //feasst_serialize(num_attempts_, ostr);
  //feasst_serialize(num_success_, ostr);
  feasst_serialize(is_finalize_delayed_, ostr);
  feasst_serialize(print_num_accepted_, ostr);
  feasst_serialize(write_weights_, ostr);
  feasst_serialize_fstobj(data_, ostr);
}

Trial::Trial(std::istream& istr) {
  istr >> class_name_;
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 575, "Trial changed, and old checkpoints cannot be restarted.");
  feasst_deserialize(&stages_, istr);

  refresh_stages_ptr_();
  feasst_deserialize_fstdr(&compute_, istr);
  feasst_deserialize(&weight_per_number_fraction_, istr);
  feasst_deserialize(&number_fraction_exclude_type_, istr);
  feasst_deserialize(&number_fraction_exclude_type_index_, istr);
  feasst_deserialize(&description_, istr);
  //feasst_deserialize(&num_attempts_, istr);
  //feasst_deserialize(&num_success_, istr);
  feasst_deserialize(&is_finalize_delayed_, istr);
  feasst_deserialize(&print_num_accepted_, istr);
  feasst_deserialize(&write_weights_, istr);
  feasst_deserialize_fstobj(&data_, istr);
}

const std::vector<std::shared_ptr<Trial> >& Trial::trials() const {
  FATAL("not implemented");
}

const Trial& Trial::trial(const int index) const {
  FATAL("not implemented");
}

double Trial::acceptance() const {
  int num_real_attempts = num_attempts() - num_auto_reject();
  if (num_real_attempts == 0) return -1;
  return static_cast<double>(num_success())/
         static_cast<double>(num_real_attempts);
}

void Trial::add_stage(std::shared_ptr<TrialStage> stage) {
  stages_.push_back(stage);
  refresh_stages_ptr_();
}

void Trial::set(std::shared_ptr<TrialCompute> compute) { compute_ = compute; }

const TrialCompute& Trial::compute() const {
  return const_cast<TrialCompute&>(*compute_);
}

int Trial::num_stages() const { return static_cast<int>(stages_.size()); }

const TrialStage& Trial::stage(const int index) const {
  return const_cast<TrialStage&>(*stages_[index]);
}

const std::vector<std::shared_ptr<TrialStage> > Trial::stages() const {
  return stages_;
}

TrialStage * Trial::get_stage_(const int index) { return stages_[index].get(); }

const Acceptance& Trial::accept() const { return *acceptance_; }

void Trial::synchronize_(const Trial& trial) { data_ = trial.data(); }
Trial::~Trial() {}
Trial::Trial(const Trial&) = default;
Trial& Trial::operator=(const Trial&) = default;

}  // namespace feasst
