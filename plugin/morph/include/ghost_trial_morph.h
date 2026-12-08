
#ifndef FEASST_MORPH_GHOST_TRIAL_MORPH_H_
#define FEASST_MORPH_GHOST_TRIAL_MORPH_H_

#include <string>
#include <memory>
#include "monte_carlo/include/modify.h"

namespace feasst {

class Accumulator;
class AlwaysReject;
class Trial;

/**
  Compute the Metropolis acceptance for a TrialMorph that is never accepted.
  Unlike TrialMorph, only the forward direction is attempted
  (e.g., particle_type -> particle_type_morph, and not the reverse).
  If there are no particles of the given type, the acceptance is zero.

  This class effectively functions as an Analyze, because it does not change the
  System.
  The Trial is always rejected; however, because the Trial interface is used
  then the System is temporarily modified.
 */
class GhostTrialMorph : public Modify {
 public:
  GhostTrialMorph(); // only use for deserialize_map.

  //@{
  /** @name Arguments
    - TrialMorph arguments.
    - Stepper arguments.
   */
  explicit GhostTrialMorph(argtype args);
  explicit GhostTrialMorph(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  /// Return the accumulated Metropolis acceptance probability, which is not
  /// truncated to a maximum of one.
  const Accumulator& metropolis_prob() const;

  std::string header(const MonteCarlo& mc) const override;
  void initialize(MonteCarlo * mc) override;
  void update(MonteCarlo * mc) override;
  std::string write(MonteCarlo * mc) override;

  // serialize
  std::string class_name() const override { return std::string("GhostTrialMorph"); }
  std::shared_ptr<Modify> create(std::istream& istr) const override {
    return std::make_shared<GhostTrialMorph>(istr); }
  std::shared_ptr<Modify> create(argtype * args) const override {
    return std::make_shared<GhostTrialMorph>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit GhostTrialMorph(std::istream& istr);
  virtual ~GhostTrialMorph();

  //@}
 private:
  std::shared_ptr<Trial> morph_;
  std::unique_ptr<AlwaysReject> criteria_;
  std::unique_ptr<Accumulator> metropolis_prob_;
};

}  // namespace feasst

#endif  // FEASST_MORPH_GHOST_TRIAL_MORPH_H_
