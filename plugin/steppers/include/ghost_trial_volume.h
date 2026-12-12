
#ifndef FEASST_STEPPERS_GHOST_TRIAL_VOLUME_H_
#define FEASST_STEPPERS_GHOST_TRIAL_VOLUME_H_

#include <memory>
#include "monte_carlo/include/modify.h"

namespace feasst {

class Accumulator;

typedef std::map<std::string, std::string> argtype;

/**
  Compute pressure using ghost volume changes that are always rejected.
  See https://doi.org/10.1063/1.472721

  Hard systems must consider only volume reductions
  (i.e., negative delta_volume_fraction), because expansions never overlap and
  result in the pressure of an ideal gas.

  \f$p = \frac{1}{\beta \Delta V}\ln \left\langle \left(\frac{V'}{V}\right)^N e^{-\beta\Delta U}\right\rangle \f$

  \f$\Delta V\f$ is the product of delta_volume_fraction and the volume when the
  first ghost volume change is attempted, and is then constant, even if the volume
  fluctuates.
  The above equation is accurate if \f$\Delta V\f$ is small.
  The systematic error is about \f$-\frac{\Delta V}{2V}\f$ multiplied by the bulk
  modulus, which is larger for dense liquids than for vapors.
  But if \f$\Delta V\f$ is too small, the average does not converge for potentials
  that are truncated without a shift, because pairs rarely cross the cutoff.
  For a Lennard-Jones liquid at a temperature of 1, the pressure in reduced units
  had a systematic error of -0.02, -0.002 and less than 0.001 with a
  delta_volume_fraction of 0.01, 0.001 and 1e-4, respectively.

  The block_stdev uses the largest blocks with at least 10 blocks, while the
  largest blocks are output.

  To improve numerical stability, a slight modification is made to the ensemble average.
  For small volume changes, the ensemble average is very close to unity.
  Thus, the implemented ensemble average is subtracted from unity, but then
  later added back when computing the pressure.
 */
class GhostTrialVolume : public Modify {
 public:
  //@{
  /** @name Arguments
    - delta_volume_fraction: ghost volume change as a fraction of the volume
      (default: 1e-4).
   */
  explicit GhostTrialVolume(argtype args = argtype());
  explicit GhostTrialVolume(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  std::string header(const MonteCarlo& mc) const override;
  void initialize(MonteCarlo * mc) override;
  void update(MonteCarlo * mc) override;
  std::string write(MonteCarlo * mc) override;

  // serialize
  std::string class_name() const override { return std::string("GhostTrialVolume"); }
  std::shared_ptr<Modify> create(std::istream& istr) const override {
    return std::make_shared<GhostTrialVolume>(istr); }
  std::shared_ptr<Modify> create(argtype * args) const override {
    return std::make_shared<GhostTrialVolume>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit GhostTrialVolume(std::istream& istr);
  ~GhostTrialVolume();

  //@}
 private:
  double delta_volume_fraction_;
  double delta_volume_ = 0.;  // zero until computed from the fraction

  // Convert an ensemble average to a pressure.
  double pressure_(const double ens_av, const double beta) const;
};

}  // namespace feasst

#endif  // FEASST_STEPPERS_GHOST_TRIAL_VOLUME_H_
