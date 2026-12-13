
#ifndef FEASST_CLUSTER_PERTURB_MOVE_AVB_H_
#define FEASST_CLUSTER_PERTURB_MOVE_AVB_H_

#include "monte_carlo/include/perturb_move.h"
#include "monte_carlo/include/perturb_rotate.h"
#include "monte_carlo/include/perturb_translate.h"

namespace feasst {

/**
  Move Select to inside or outside the AV of anchor.
  If Select has more than one site, also give it a random orientation about
  TrialSelect::pivot_index, the site that is placed relative to the AV.
 */
class PerturbMoveAVB : public PerturbMove {
 public:
  /**
    args:
    - inside: true if selecting in the AV, otherwise out (default: true).
      Not implemented for grand_canonical.
    - neighbor_index: NeighborCriteria index contained in System (default: 0).
   */
  explicit PerturbMoveAVB(argtype args = argtype());
  explicit PerturbMoveAVB(argtype * args);

  /// Return neighbor_index
  int neighbor_index() const { return neighbor_; }

  // Between begin_stage and mid_stage, the old configuration is perturbed into
  // the region that the particle leaves.
  // The extra steps of the old configuration must be generated the same way as
  // the reverse move.
  // See Fig. 16 of https://doi.org/10.33011/livecoms.6.1.3289
  void begin_stage(const TrialSelect& select) override { is_old_ = true; }
  void mid_stage(const TrialSelect& select, const System& system) override {
    is_old_ = false; }

  void move(const bool is_position_held,
            System * system,
            TrialSelect * select,
            Random * random,
            Acceptance * acceptance) override;

  // serialize
  std::shared_ptr<Perturb> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit PerturbMoveAVB(std::istream& istr);
  virtual ~PerturbMoveAVB() {}

 private:
  int neighbor_;
  PerturbRotate rotate_;
  bool inside_;

  // temporary
  bool is_old_ = false;
  PerturbTranslate translate_;
  Position displace_;
};

inline std::shared_ptr<PerturbMoveAVB> MakePerturbMoveAVB(
    argtype args = argtype()) {
  return std::make_shared<PerturbMoveAVB>(args);
}

}  // namespace feasst

#endif  // FEASST_CLUSTER_PERTURB_MOVE_AVB_H_
