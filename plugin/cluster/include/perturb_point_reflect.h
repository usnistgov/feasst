
#ifndef FEASST_CLUSTER_PERTURB_POINT_REFLECT_H_
#define FEASST_CLUSTER_PERTURB_POINT_REFLECT_H_

#include "math/include/position.h"
#include "monte_carlo/include/perturb_move.h"

namespace feasst {

/**
  Reflect the positions of the selection through a point.
  In 3D, this replaces each particle with its mirror image.
  Thus, particles cannot have dihedrals with energies that depend on the sign of
  the angle (see BondFourBody::is_mirror_symmetric).
 */
class PerturbPointReflect : public PerturbMove {
 public:
  explicit PerturbPointReflect(argtype args = argtype());

  /// Initialize minimum and maximum tunable parameter based on domain.
  void precompute(TrialSelect * select, System * system) override;

  /// Change the position in the selection given a point reflection.
  void update_selection(const Position& reflect,
      TrialSelect * select);

  /// Move the selected particles given a point reflection.
  void move(
      const Position& reflect,
      System * system,
      TrialSelect * select);

  /// Move the selected particles using the tuning parameter.
  void move(const bool is_position_held, System * system,
    TrialSelect * select, Random * random, Acceptance * acceptance) override;

  // serialize
  std::shared_ptr<Perturb> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit PerturbPointReflect(std::istream& istr);
  virtual ~PerturbPointReflect() {}

 private:
  void check_mirror_symmetric_(const System& system,
    const TrialSelect& select) const;

  // temporary objects
  Position reflect_;
};

inline std::shared_ptr<PerturbPointReflect> MakePerturbPointReflect(
    argtype args = argtype()) {
  return std::make_shared<PerturbPointReflect>(args);
}

}  // namespace feasst

#endif  // FEASST_CLUSTER_PERTURB_POINT_REFLECT_H_
