
#ifndef FEASST_SYSTEM_VISIT_MODEL_INTRA_H_
#define FEASST_SYSTEM_VISIT_MODEL_INTRA_H_

#include <map>
#include <string>
#include <memory>
#include <vector>
#include "system/include/visit_model.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/**
  Intra-particle interactions are computed here.
  This does not include bonded interaction energies, but "inter"-like models
  such as LennardJones interactions between sites in the same particle
  (e.g., chains).
 */
class VisitModelIntra : public VisitModel {
 public:
  //@{
  /** @name Arguments
    - intra_cut: ignore the interaction between a pair of sites when the difference
      between their indices, |i-j| <= intra_cut (integer, default: -1).
   */
  explicit VisitModelIntra(argtype args = argtype());
  explicit VisitModelIntra(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  int intra_cut() const { return intra_cut_; }
  void set_intra_cut(const int cut) { intra_cut_ = cut; }
  void compute(
      ModelTwoBody * model,
      const ModelParams& model_params,
      const Select& selection,
      Configuration * config,
      const int group_index) override;
  void compute(
      ModelTwoBody * model,
      const ModelParams& model_params,
      Configuration * config,
      const int group_index) override;
  std::shared_ptr<VisitModel> create(std::istream& istr) const override {
    return std::make_shared<VisitModelIntra>(istr); }
  std::shared_ptr<VisitModel> create(argtype * args) const override {
    return std::make_shared<VisitModelIntra>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit VisitModelIntra(std::istream& istr);
  ~VisitModelIntra() {}

  //@}
 private:
  int intra_cut_;

  // temporary, not serialized
  std::vector<int> sites1_, sites2_, difference_;
  void remove_excluded_(const Select& selection, const int particle_index,
                        std::vector<int> * sites);
};

inline std::shared_ptr<VisitModelIntra> MakeVisitModelIntra(
    argtype args = argtype()) {
  return std::make_shared<VisitModelIntra>(args);
}

}  // namespace feasst

#endif  // FEASST_SYSTEM_VISIT_MODEL_INTRA_H_
