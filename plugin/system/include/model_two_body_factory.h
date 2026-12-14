
#ifndef FEASST_SYSTEM_MODEL_TWO_BODY_FACTORY_H_
#define FEASST_SYSTEM_MODEL_TWO_BODY_FACTORY_H_

#include <memory>
#include <vector>
#include "system/include/model_two_body.h"

namespace feasst {

/**
  Contains a collection of two-body models.
  This allows the visitor to consider multiple two-body models for each
  pairwise interaction.
 */
class ModelTwoBodyFactory : public ModelTwoBody {
 public:
  //@{
  /** @name Arguments
    - models: comma-separated list of ModelTwoBody names.
    - model_file: if not empty, file name that lists the ModelTwoBody
      (default: empty).
      The first line is simply ModelTwoBodyFactory.
      The second line is empty.
      The remaining lines are for creating each ModelTwoBody.
   */
  explicit ModelTwoBodyFactory(argtype args = argtype());
  explicit ModelTwoBodyFactory(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  /// Add a vector of two body models.
  void add(std::vector<std::shared_ptr<ModelTwoBody> > models);

  /// Add a two body model.
  void add(std::shared_ptr<ModelTwoBody> model) {
    models_.push_back(model);
    two_body_models_.clear();
    two_body_sources_.clear(); }

  /// Return the number of two body models.
  int num() const { return static_cast<int>(models_.size()); }

  /// Return a two body model by index.
  const Model * model(const int index) const { return models_[index].get(); }

  double energy(
      const double squared_distance,
      const int type1,
      const int type2,
      const ModelParams& model_params) override;

  /// Same as energy for many pairs, using ModelTwoBody::energies of each
  /// model (see ModelTwoBody::energies).
  void energies(
      const double * squared_distance,
      const int num,
      const int type1,
      const int type2,
      const ModelParams& model_params,
      double * energy) override;

  /// The terms of each model, if each is given by PairTerms, and there is no
  /// more than one Lennard-Jones and one Coulomb term.
  bool pair_terms(
      const int type1,
      const int type2,
      const ModelParams& model_params,
      PairTerms * terms) override;

  void precompute(Configuration * config, ModelParams * params) override;
  void restore_derived(Configuration * config, ModelParams * params) override;

  // serialize
  std::shared_ptr<Model> create(std::istream& istr) const override {
    return std::make_shared<ModelTwoBodyFactory>(istr); }
  std::shared_ptr<Model> create(argtype * args) const override {
    return std::make_shared<ModelTwoBodyFactory>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit ModelTwoBodyFactory(std::istream& istr);

  //@}
 protected:
  void serialize_model_two_body_factory_(std::ostream& ostr) const;
  std::vector<std::shared_ptr<Model> > models_;

 private:
  // temporary and not serialized
  std::vector<double> energies_;
  // The models as ModelTwoBody, and the models that they were found from.
  std::vector<ModelTwoBody *> two_body_models_;
  std::vector<const Model *> two_body_sources_;
  bool is_two_body_ = false;
  // Find the models as ModelTwoBody, if not already or if they changed.
  void find_two_body_();
};

inline std::shared_ptr<ModelTwoBodyFactory> MakeModelTwoBodyFactory(
    argtype args = argtype()) {
  return std::make_shared<ModelTwoBodyFactory>(args);
}

std::shared_ptr<ModelTwoBodyFactory> MakeModelTwoBodyFactory(
    std::shared_ptr<ModelTwoBody> model1,
    std::shared_ptr<ModelTwoBody> model2);

}  // namespace feasst

#endif  // FEASST_SYSTEM_MODEL_TWO_BODY_FACTORY_H_
