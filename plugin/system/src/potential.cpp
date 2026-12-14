#include <memory>
#include "utils/include/io.h"
#include "utils/include/arguments_extra.h"
#include "utils/include/serialize.h"
#include "utils/include/cache.h"
#include "utils/include/debug.h"
#include "math/include/utils_math.h"
#include "math/include/table.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "configuration/include/model_params.h"
#include "system/include/model.h"
#include "system/include/visit_model.h"
#include "system/include/model_empty.h"
#include "system/include/model_two_body.h"
#include "system/include/model_two_body_table.h"
#include "system/include/potential.h"

namespace feasst {

Potential::Potential(argtype * args) {
  cache_ = std::make_shared<Cache>();
  // parse group_index
  if (used("group_index", *args)) {
    WARN("Deprecated Potential::group_index->group (name)");
    group_index_ = integer("group_index", args, 0);
    ASSERT(!used("group", *args), "group and group_index cannot both be used");
  } else {
    group_index_ = 0;
    group_ = str("group", args, "");
  }
  if (used("cell_index", *args)) {
    ASSERT(group_index_ == 0 && group_.empty(),
      "cell_index overrides group_index");
    group_index_ = integer("cell_index", args);
  }
  prevent_cache_ = boolean("prevent_cache", args, false);
  table_size_ = integer("table_size", args, 0);
  table_hs_threshold_ = dble("table_hard_sphere_threshold", args, 0.85);

  // override args
  DEBUG("parsing model params");
  for (std::map<std::string, std::shared_ptr<ModelParam>>::iterator iter = ModelParam().deserialize_map().begin(); iter != ModelParam().deserialize_map().end(); ++iter) {
    const std::string param = iter->first;
    // loop through map arg keys
    for (auto it = args->cbegin(); it != args->cend();) {
      const std::string key = it->first;
      // if map key begins with param, add it to override_args_
      const int size = static_cast<int>(param.length());
      DEBUG("size " << size);
      DEBUG("key " << key);
      DEBUG("param " << param);
      if (key.substr(0, size) == param) {
        DEBUG("** extracting param:"  << key);
        override_args_.insert({key, str(key, *args)});
        it = args->erase(it);
      } else {
        ++it;
      }
    }
  }
  if (used("configuration_index", *args)) {
    WARN("Deprecated Potential::configuration_index->config (see Configuration::name)");
  }
  configuration_index_ = feasst::integer("configuration_index", args, 0);
  config_ = feasst::str("config", args, "");
}
Potential::~Potential() {}

Potential::Potential(std::shared_ptr<Model> model,
                     argtype args) : Potential(&args) {
  model_ = model;
  visit_model_ = std::make_shared<VisitModel>();
  feasst_check_all_used(args);
}

Potential::Potential(std::shared_ptr<VisitModel> visit_model,
                     argtype args) : Potential(&args) {
  model_ = std::make_shared<ModelEmpty>();
  visit_model_ = visit_model;
  feasst_check_all_used(args);
}

Potential::Potential(
    std::shared_ptr<Model> model,
    std::shared_ptr<VisitModel> visit_model,
    argtype args) : Potential(&args) {
  model_ = model;
  visit_model_ = visit_model;
  feasst_check_all_used(args);
}

Potential::Potential(argtype args) : Potential(&args) {
  DEBUG("parsing model. args: " << str(args));
  model_ = ModelTwoBody().factory(str("Model", &args, "ModelEmpty"), &args);
  DEBUG("parsing visit model. args: " << str(args));
  const std::string name = str("VisitModel", &args, "VisitModel");
  DEBUG("VisitModel name: " << name);
  visit_model_ = VisitModel().factory(name, &args);
  DEBUG(visit_model_->class_name());
  DEBUG("checking args: " << str(args));
  feasst_check_all_used(args);
}

void Potential::set(const ModelParams& model_params) {
  model_params_override_ = true;
  model_params_ = std::make_shared<ModelParams>(model_params);
}

void Potential::set_model_param(const std::string& name,
    const int site_type,
    const double value) {
  ASSERT(model_params_override_, "you must first initialize model params "
    << "before setting them.");
  model_params_->set(name, site_type, value);
}
void Potential::set_model_param(const std::string& name,
    const int site_type,
    const double value,
    const Configuration& config) {
  if (!model_params_override_) {
    set_model_params(config);
  }
  set_model_param(name, site_type, value);
}

void Potential::set_model_param(const std::string& name,
    const int site_type0,
    const int site_type1,
    const double value) {
  ASSERT(model_params_override_, "you must first initialize model params "
    << "before setting them.");
  model_params_->set(name, site_type0, site_type1,  value);
}
void Potential::set_model_param(const std::string& name,
    const int site_type0,
    const int site_type1,
    const double value,
    const Configuration& config) {
  if (!model_params_override_) {
    set_model_params(config);
  }
  set_model_param(name, site_type0, site_type1, value);
}


const ModelParams& Potential::model_params() const {
  ASSERT(model_params_override_, "When model parameters are not overridden, "
    << "you must also provide the configuration as an argument.");
  return *model_params_;
}

const ModelParams& Potential::model_params(const Configuration& config) const {
  if (model_params_override_) {
    return *model_params_;
  }
  return config.model_params();
}

double Potential::energy(Configuration * config) {
  ASSERT(visit_model_, "visitor must be set.");
  if (prevent_cache_ || !cache_->is_unloading(&stored_energy_)) {
    if (model_params_override_) {
      stored_energy_ = model_->compute(*model_params_, group_index_, config,
                                       visit_model_.get());
    } else {
      stored_energy_ = model_->compute(group_index_, config, visit_model_.get());
    }
    DEBUG("caching " << stored_energy_ << " in " << model_->class_name());
    cache_->load(stored_energy_);
  }
  return stored_energy_;
}

void Potential::check_unoptimized(Configuration * config,
    const double tolerance, const int decimal_places) {
  visit_model_->check_unoptimized(model_.get(), model_params(*config), config,
    group_index_, stored_energy_, tolerance, decimal_places);
}

double Potential::select_energy(const Select& select, Configuration * config) {
  ASSERT(visit_model_, "visitor must be set.");
  if (prevent_cache_ || !cache_->is_unloading(&stored_energy_)) {
    if (model_params_override_) {
      stored_energy_ = model_->compute(*model_params_, select, group_index_,
                                       config, visit_model_.get());
    } else {
      stored_energy_ = model_->compute(select, group_index_, config,
                                       visit_model_.get());
    }
    DEBUG("caching " << stored_energy_ << " in " << model_->class_name());
    cache_->load(stored_energy_);
  }
  return stored_energy_;
}

int Potential::cell_index() const {
  ASSERT(visit_model_->class_name() == "VisitModelCell", "error");
  return group_index();
}

bool Potential::does_cutoff_fit_domain(const Configuration& config,
    const bool fatal) const {
  ASSERT(config.dimension() == 2 || config.dimension() == 3,
    "Domain must be 2 or 3 dimensions. Please initialize Domain::side_length.");
  const ModelParams& params = model_params(config);
  const double max_cutoff = maximum(params.select("cutoff").values());
  //const double half_min_side = 0.5*config.domain().inscribed_sphere_diameter();
  //if (max_cutoff - NEAR_ZERO > half_min_side) {
  if (!config.domain().is_minimum_image_for_cutoff(max_cutoff)) {
    ASSERT(!fatal, "The maximum cutoff: " << max_cutoff <<
      " is greater than half of a periodic side length");
    return false;
  }
  return true;
}

ModelParams * Potential::get_model_params(Configuration * config) {
  if (model_params_) {
    return model_params_.get();
  }
  return config->get_model_params();
}

void Potential::precompute(Configuration * config) {
  if (!group_.empty()) {
    group_index_ = config->group_index(group_);
  }
  // ModelParam override args
  if (override_args_.size() != 0) {
    argtype args = override_args_;
    for (std::map<std::string, std::shared_ptr<ModelParam>>::iterator iter = ModelParam().deserialize_map().begin(); iter != ModelParam().deserialize_map().end(); ++iter) {
      const std::string param = iter->first;
      if (used(param, args)) {
        const double value = dble(param, &args);
        for (int site_type = 0; site_type < config->num_site_types(); ++site_type) {
          set_model_param(param, site_type, value, *config);
        }
      }
      for (int site_type = 0; site_type < config->num_site_types(); ++site_type) {
        std::string param_arg;
        if (config->find_model_param_arg(param, {site_type}, args, &param_arg)) {
          set_model_param(param, site_type, dble(param_arg, &args), *config);
        }
      }
      for (int site1 = 0; site1 < config->num_site_types(); ++site1) {
        for (int site2 = site1; site2 < config->num_site_types(); ++site2) {
          std::string param_arg;
          if (config->find_model_param_arg(param, {site1, site2}, args, &param_arg)) {
            set_model_param(param, site1, site2, dble(param_arg, &args), *config);
          }
        }
      }
    }
    feasst_check_all_used(args);
  }

  ModelParams * params = get_model_params(config);
  visit_model_->precompute(config, params);
  model_->precompute(config, params);
  does_cutoff_fit_domain(*config, true);

  if (table_size_ > 0) {
    ASSERT(model_->num_body() == 2, "tables are only implemented for two "
      << "body simulations");
    tabulated_model_ = model_;
    tabulated_size_ = table_size_;
    build_table_(config, params);
    // set table size to zero to prevent recomputing
    table_size_ = 0;
  }
}

void Potential::build_table_(Configuration * config, ModelParams * params) {
  auto table = MakeModelTwoBodyTable({{"hard_sphere_threshold",
                                       str(table_hs_threshold_)}});
  table->precompute(config, params);
  table->set(*params, tabulated_size_, tabulated_model_.get());
  model_ = table;
}

void Potential::restore_derived(Configuration * config) {
  ModelParams * params = get_model_params(config);
  visit_model_->restore_derived(config, params);
  if (tabulated_model_) {
    tabulated_model_->restore_derived(config, params);
    if (!model_) build_table_(config, params);
  } else {
    model_->restore_derived(config, params);
  }
}

void Potential::check(const Configuration& config) const {
  visit_model_->check(config);
}

void Potential::serialize(std::ostream& ostr) const {
  feasst_serialize_version(434, ostr);
  feasst_serialize(group_index_, ostr);
  feasst_serialize(group_, ostr);
  feasst_serialize_fstdr(visit_model_, ostr);
  // Instead of a table, serialize the model it was built from.
  // System restores the table after deserialization.
  feasst_serialize(tabulated_size_, ostr);
  if (tabulated_model_) {
    feasst_serialize_fstdr(tabulated_model_, ostr);
  } else {
    feasst_serialize_fstdr(model_, ostr);
  }
  feasst_serialize(stored_energy_, ostr);
  feasst_serialize(model_params_override_, ostr);
  if (model_params_override_) {
    feasst_serialize(model_params_, ostr);
  }
  feasst_serialize(cache_, ostr);
  feasst_serialize(prevent_cache_, ostr);
  feasst_serialize(table_size_, ostr);
  feasst_serialize(table_hs_threshold_, ostr);
  feasst_serialize(override_args_, ostr);
  feasst_serialize(config_, ostr);
  feasst_serialize(configuration_index_, ostr);
}

Potential::Potential(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 434, "Potential changed in v0.26.0 to not store tables, "
    << "and checkpoint files of older versions cannot be restarted. "
    << "Version: " << version);
  feasst_deserialize(&group_index_, istr);
  feasst_deserialize(&group_, istr);
  feasst_deserialize_fstdr(&visit_model_, istr);
  feasst_deserialize(&tabulated_size_, istr);
  if (tabulated_size_ > 0) {
    feasst_deserialize_fstdr(&tabulated_model_, istr);
  } else {
    feasst_deserialize_fstdr(&model_, istr);
  }
  feasst_deserialize(&stored_energy_, istr);
  feasst_deserialize(&model_params_override_, istr);
  if (model_params_override_) {
    feasst_deserialize(&model_params_, istr);
  }
  feasst_deserialize(&cache_, istr);
  feasst_deserialize(&prevent_cache_, istr);
  feasst_deserialize(&table_size_, istr);
  feasst_deserialize(&table_hs_threshold_, istr);
  feasst_deserialize(&override_args_, istr);
  feasst_deserialize(&config_, istr);
  feasst_deserialize(&configuration_index_, istr);
}

void Potential::set_model_params(const Configuration& config) {
  set(config.model_params().deep_copy());
}

void Potential::synchronize_(const Potential& potential,
    const Select& perturbed) {
  visit_model_->synchronize_(potential.visit_model(), perturbed);
  stored_energy_ = potential.stored_energy_;
}

const Cache& Potential::cache() const { return *cache_; }

void Potential::load_cache(const bool load) { cache_->set_load(load); }

void Potential::unload_cache(const Potential& potential) {
  DEBUG("unloading Potential cache");
  cache_->set_unload(potential.cache());
}

const VisitModel& Potential::visit_model() const {
  return const_cast<VisitModel&>(*visit_model_); }

void Potential::set_visit_model_(std::shared_ptr<VisitModel> visit) {
  visit_model_ = visit;
}

void Potential::change_volume(const double delta_volume, const int dimension,
    Configuration * config) {
  visit_model_->change_volume(delta_volume, dimension, config);
  does_cutoff_fit_domain(*config, true);
}

void Potential::revert(const Select& select) { visit_model_->revert(select); }

void Potential::finalize(const Select& select, Configuration * config) {
  visit_model_->finalize(select, config);
}

const Model& Potential::model() const {
  ASSERT(model_, "The table was not restored after deserialization. "
    << "See System::restore_derived.");
  return const_cast<Model&>(*model_);
}

void Potential::set_model_index(const int index) {
  model_->set_model_index(index);
}

}  // namespace feasst
