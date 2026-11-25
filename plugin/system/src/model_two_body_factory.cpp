#include <memory>
#include "utils/include/arguments_extra.h"
#include "utils/include/file.h"
#include "utils/include/serialize.h"
#include "system/include/model_two_body_factory.h"

namespace feasst {

FEASST_MAPPER(ModelTwoBodyFactory,);

ModelTwoBodyFactory::ModelTwoBodyFactory(argtype * args) {
  class_name_ = "ModelTwoBodyFactory";
  std::string model_file = str("model_file", args, "");
  if (!model_file.empty()) {
    ASSERT(!used("model0", *args),
      "ModelTwoBodyFactory should not be given both model_file and model0");
    ASSERT(file_exists(model_file),
      "model_file: " << model_file << "not found");
    std::ifstream file(model_file);
    ASSERT(file.good(), "error");
    const bool is_found = find("ModelTwoBodyFactory", file);
    ASSERT(is_found, "ModelTwoBodyFactory not found in " << model_file);
    std::string line;
    std::getline(file, line);
    ASSERT(line.empty(), "error");
    while (std::getline(file, line)) {
      DEBUG(line);
      std::pair<std::string, argtype> margs = parse_line(line, NULL, NULL);
      auto model = ModelTwoBody().factory(margs.first, &margs.second);
      feasst_check_all_used(margs.second);
      models_.push_back(model);
    }
  } else if (used("models", *args)) {
    const std::vector<std::string> mods = split(feasst::str("models", args), ',');
    for (const std::string& mod : mods) {
      models_.push_back(ModelTwoBody().factory(mod, args));
    }
  } else {
    int model_index = 0;
    std::stringstream key;
    key << "model" << model_index;
    while (used(key.str(), *args)) {
      WARN("Deprecated ModelTwoBodyFactory::model[i]->models");
      const std::string model_name = str(key.str(), args);
      auto model = ModelTwoBody().factory(model_name, args);
      models_.push_back(model);
      ++model_index;
      key.str("");
      key << "model" << model_index;
    }
  }
  DEBUG("num " << num());
}
ModelTwoBodyFactory::ModelTwoBodyFactory(argtype args) : ModelTwoBodyFactory(&args) {
  feasst_check_all_used(args);
}

void ModelTwoBodyFactory::add(
    std::vector<std::shared_ptr<ModelTwoBody> > models) {
  for (auto model : models) {
    add(model);
  }
}

void ModelTwoBodyFactory::precompute(Configuration * config, ModelParams * params) {
  for (const std::shared_ptr<Model>& model : models_) {
    model->precompute(config, params);
  }
}

double ModelTwoBodyFactory::energy(
    const double squared_distance,
    const int type1,
    const int type2,
    const ModelParams& model_params) {
  double en = 0;
  // for (const std::shared_ptr<Model> model : models_) {
  for (int im = 0; im < num(); ++im) {
    en += models_[im]->energy(squared_distance, type1, type2, model_params);
  }
//    int index = 0;
//    while ((index < static_cast<int>(models_.size())) and
//           (en < NEAR_INFINITY)) {
//      en += models_[index]->energy(squared_distance,
//                                   type1, type2, model_params);
//      ++index;
//    }
  // DEBUG("en " << en);
  return en;
}

void ModelTwoBodyFactory::find_two_body_() {
  // Find the models as ModelTwoBody once, because dynamic_cast is slow, and
  // again if any of the models changed.
  bool is_same =
    static_cast<int>(two_body_sources_.size()) == this->num() &&
    static_cast<int>(two_body_models_.size()) == this->num();
  for (int im = 0; is_same && im < this->num(); ++im) {
    is_same = (two_body_sources_[im] == models_[im].get());
  }
  if (!is_same) {
    two_body_models_.clear();
    two_body_sources_.clear();
    is_two_body_ = true;
    for (int im = 0; im < this->num(); ++im) {
      ModelTwoBody * model = dynamic_cast<ModelTwoBody *>(models_[im].get());
      two_body_models_.push_back(model);
      two_body_sources_.push_back(models_[im].get());
      if (!model) {
        is_two_body_ = false;
      }
    }
  }
}

bool ModelTwoBodyFactory::pair_terms(
    const int type1,
    const int type2,
    const ModelParams& model_params,
    PairTerms * terms) {
  find_two_body_();
  // derived classes do not inherit this optimization.
  if (!is_two_body_ || class_name() != "ModelTwoBodyFactory") {
    return false;
  }
  *terms = PairTerms();
  for (ModelTwoBody * model : two_body_models_) {
    PairTerms model_terms;
    if (!model->pair_terms(type1, type2, model_params, &model_terms)) {
      return false;
    }
    if (model_terms.lj) {
      if (terms->lj || model_terms.coulomb) {
        return false;
      }
      terms->lj = true;
      terms->lj_sigma_squared = model_terms.lj_sigma_squared;
      terms->lj_four_epsilon = model_terms.lj_four_epsilon;
      terms->lj_hard_sphere_squared = model_terms.lj_hard_sphere_squared;
      terms->lj_shift = model_terms.lj_shift;
      terms->lj_energy_shift = model_terms.lj_energy_shift;
      terms->lj_force_shift = model_terms.lj_force_shift;
      terms->lj_force_shift_value = model_terms.lj_force_shift_value;
      terms->lj_cutoff = model_terms.lj_cutoff;
    } else if (model_terms.coulomb) {
      if (terms->coulomb) {
        return false;
      }
      terms->coulomb = true;
      terms->coulomb_prefactor = model_terms.coulomb_prefactor;
      terms->coulomb_hard_sphere_squared =
        model_terms.coulomb_hard_sphere_squared;
      terms->coulomb_alpha = model_terms.coulomb_alpha;
      terms->coulomb_max_cutoff = model_terms.coulomb_max_cutoff;
      terms->coulomb_table = model_terms.coulomb_table;
    } else {
      return false;
    }
  }
  return terms->lj || terms->coulomb;
}

void ModelTwoBodyFactory::energies(
    const double * squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * energy) {
  assert_separate_(squared_distance, num, energy);
  find_two_body_();
  // derived classes do not inherit this optimization.
  if (!is_two_body_ || class_name() != "ModelTwoBodyFactory") {
    ModelTwoBody::energies(squared_distance, num, type1, type2, model_params,
                           energy);
    return;
  }
  // The energies of the models are added in the same order as energy.
  if (static_cast<int>(energies_.size()) < num) {
    energies_.resize(num);
  }
  for (int i = 0; i < num; ++i) {
    energy[i] = 0.;
  }
  for (int im = 0; im < this->num(); ++im) {
    two_body_models_[im]->energies(
      squared_distance, num, type1, type2, model_params, energies_.data());
    for (int i = 0; i < num; ++i) {
      energy[i] += energies_[i];
    }
  }
}

void ModelTwoBodyFactory::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_two_body_factory_(ostr);
}

void ModelTwoBodyFactory::serialize_model_two_body_factory_(std::ostream& ostr) const {
  serialize_model_(ostr);
  feasst_serialize_version(573, ostr);
  feasst_serialize_fstdr(models_, ostr);
}

ModelTwoBodyFactory::ModelTwoBodyFactory(std::istream& istr)
  : ModelTwoBody(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(573 == version, version);
  { // HWH for unknown reasons, template deserialization fails here.
    int dim1;
    istr >> dim1;
    models_.resize(dim1);
    for (int index = 0; index < dim1; ++index) {
      // feasst_deserialize_fstdr(models_[index], istr);
      {
        int existing;
        istr >> existing;
        if (existing != 0) {
          models_[index] = models_[index]->deserialize(istr);
        }
      }
    }
  }
}

std::shared_ptr<ModelTwoBodyFactory> MakeModelTwoBodyFactory(
    std::shared_ptr<ModelTwoBody> model1,
    std::shared_ptr<ModelTwoBody> model2) {
  auto fac = std::make_shared<ModelTwoBodyFactory>();
  fac->add(model1);
  fac->add(model2);
  return fac;
}

}  // namespace feasst
