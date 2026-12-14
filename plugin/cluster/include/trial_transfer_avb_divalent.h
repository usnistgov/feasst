
#ifndef FEASST_CLUSTER_TRIAL_TRANSFER_AVB_DIVALENT_H_
#define FEASST_CLUSTER_TRIAL_TRANSFER_AVB_DIVALENT_H_

#include <memory>
#include "monte_carlo/include/trial.h"
#include "monte_carlo/include/trial_factory.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/// Attempt TrialAddAVBDivalent or TrialRemoveAVBDivalent with equal probability
class TrialTransferAVBDivalent : public TrialFactoryNamed {
 public:
  //@{
  /** @name Arguments
    Each particle must have only one site.
    - particle_type: type of first particle.
    - particle_type_a: type of second added particle in AV of first.
    - particle_type_b: type of third added particle in AV of first.
    - neighbor_index: NeighborCriteria index contained in System (default: 0).
      The site_type0 and site_type1 must be given, and different.
    - TrialStage arguments, which apply to each of the three stages.
      A reference potential (ref) is required to remove.
    - Trial arguments.
   */
  explicit TrialTransferAVBDivalent(argtype args = argtype());
  explicit TrialTransferAVBDivalent(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  std::shared_ptr<TrialFactoryNamed> create(argtype * args) const override {
    return std::make_shared<TrialTransferAVBDivalent>(args); }
  virtual ~TrialTransferAVBDivalent() {}
  //@}
};

inline std::shared_ptr<TrialTransferAVBDivalent> MakeTrialTransferAVBDivalent(argtype args = argtype()) {
  return std::make_shared<TrialTransferAVBDivalent>(args); }

}  // namespace feasst

#endif  // FEASST_CLUSTER_TRIAL_TRANSFER_AVB_DIVALENT_H_
