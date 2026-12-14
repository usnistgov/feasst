
#ifndef FEASST_MODELS_LENNARD_JONES_CUT_SHIFT_H_
#define FEASST_MODELS_LENNARD_JONES_CUT_SHIFT_H_

#include "models/include/lennard_jones_alpha.h"

namespace feasst {

/**
  The Lennard-Jones potential, \f$U_{LJ}\f$ is described in LennardJonesAlpha.
  This class implements the cut and shifted (CS) version which ensures \f$U(r_c)=0\f$.

  \f$ U_{LJ}^{CS}(r) = \left\{
    \begin{array}{lr}
      U_{LJ}(r) - U_{LJ}(r_c) & : r < r_c \\
      0 & : r \ge r_c
    \end{array}
  \right. \f$

  For a Weeks-Chandler-Andersen (WCA) potential, use this class with a cutoff
  of \f$2^{1/6}\sigma\f$.
  For example, in the text interface with \f$\sigma=1\f$:

  \code
  Configuration [...] cutoff=1.122462048309373
  Potential Model=LennardJonesCutShift
  \endcode

  In C++, LennardJonesAlpha::set_wca computes these cutoffs:

  \code
  auto wca = MakeLennardJonesCutShift();
  ModelParams wca_params = config.model_params();  // copy model params
  wca->set_wca(type1, type2, &wca_params);  // set cutoff
  wca->precompute(&config, &wca_params);  // compute shifts, etc.
  auto potential = MakePotential(wca);
  potential->set(wca_params);  // use wca_params
  \endcode


 */
class LennardJonesCutShift : public LennardJonesAlpha {
 public:
  explicit LennardJonesCutShift(argtype args = argtype());
  explicit LennardJonesCutShift(argtype * args);

  // HWH some issues with this implementation include
  // - what if model params change, or is defined different by a special potential
  // - how to simplify user interface
  /// Precompute the shift factor for optimization, given existing model parameters.
  void precompute(Configuration * config, ModelParams * params) override;

  double energy(
      const double squared_distance,
      const int type1,
      const int type2,
      const ModelParams& model_params) override;

  std::shared_ptr<Model> create(std::istream& istr) const override {
    return std::make_shared<LennardJonesCutShift>(istr); }
  std::shared_ptr<Model> create(argtype * args) const override {
    return std::make_shared<LennardJonesCutShift>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit LennardJonesCutShift(std::istream& istr);
  virtual ~LennardJonesCutShift() {}

  void energies(
      const double * squared_distance,
      const int num,
      const int type1,
      const int type2,
      const ModelParams& model_params,
      double * energy) override;

  bool pair_terms(
      const int type1,
      const int type2,
      const ModelParams& model_params,
      PairTerms * terms) override;

private:
  EnergyAtCutOff shift_;
};

inline std::shared_ptr<LennardJonesCutShift> MakeLennardJonesCutShift(
    argtype args = argtype()) {
  return std::make_shared<LennardJonesCutShift>(args);
}

}  // namespace feasst

#endif  // FEASST_MODELS_LENNARD_JONES_CUT_SHIFT_H_
