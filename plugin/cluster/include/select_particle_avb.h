
#ifndef FEASST_PARTICLE_AVB_SELECT_PARTICLE_AVB_H_
#define FEASST_PARTICLE_AVB_SELECT_PARTICLE_AVB_H_

#include <memory>
#include "configuration/include/select.h"
#include "monte_carlo/include/trial_select_particle.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/**
  Select a random particle as target, then select another particle
 that has
  a site either inside or outside the aggregation volume (AV) of
  target_site.
  Inside selections may optionally set the anchor to a second target particle,
  allowing for inside->inside moves.
  In that case, the first target is the second particle in the anchor.
 */
class SelectParticleAVB : public TrialSelect {
 public:
  //@{
  /** @name Arguments
   */

  /*
    Users typically do not set the following values:
    - grand_canonical: true if used for grand canonical, false otherwise.
    - rxvb: true if used for rxvb, false otherwise (default: false).
    - inside: true if selecting in the AV, otherwise out (default: true).
      Not implemented for grand_canonical.
    - second_target: if true, set anchor to a second target particle
      (default: false).
   */
  // whole_particle (default: true) is not listed above because it is only for
  // TrialGrow: if false, mobile is only the AVB site, and the following stages
  // place the other sites.
  /**
    args:
    - target_particle_type: type of target particle (default: 0).
    - target_site: name of target site (default: the first site).
    - site: name of site on particle_type to put in AV of target site
      (default: the first site).
      This is the specific site name, not the site type name.
    - neighbor_index: NeighborCriteria index contained in System (default: 0).
    - TrialSelect arguments.
   */
  explicit SelectParticleAVB(argtype args = argtype());
  explicit SelectParticleAVB(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  /// Return the index of the AVB site in mobile.
  int pivot_index() const override;

  // ghost is set in precompute
  void precompute(System * system) override;
  bool select(const Select& perturbed,
              System* system,
              Random * random,
              TrialSelect * previous_select) override;

  std::shared_ptr<TrialSelect> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit SelectParticleAVB(std::istream& istr);
  virtual ~SelectParticleAVB() {}

  //@}
 protected:
  void serialize_select_particle_avb_(std::ostream& ostr) const;

 private:
  int neighbor_;
  int site_index_ = -123;
  std::string site_index_name_;
  bool grand_canonical_;
  bool inside_;
  bool is_second_target_;
  bool rxvb_;
  bool whole_particle_;
  TrialSelectParticle select_target_;
  TrialSelectParticle select_mobile_;

  // temporary
  Select target_;
  Select second_target_;
  Select empty_;
  Select neighbors_;
};

inline std::shared_ptr<SelectParticleAVB> MakeSelectParticleAVB(
    argtype args = argtype()) {
  return std::make_shared<SelectParticleAVB>(args);
}

}  // namespace feasst

#endif  // FEASST_PARTICLE_AVB_SELECT_PARTICLE_AVB_H_
