
#ifndef FEASST_SYSTEM_MODEL_TWO_BODY_H_
#define FEASST_SYSTEM_MODEL_TWO_BODY_H_

#include "system/include/model.h"

namespace feasst {

class Table1D;
class VisitModel;

/**
  The energy of a pair of site types as a sum of terms of known forms, for
  visitors that compute many pairs in one loop (e.g., VisitModelFlat).
  See ModelTwoBody::pair_terms.

  The energy is 0, plus the Lennard-Jones term if lj, plus the Coulomb term if
  coulomb (the order of two terms does not change the sum).

  Lennard-Jones (alpha = 6):
  \f$U - U_{shift} - (r - r_c)U'_{shift}\f$, where the shifts are zero
  unless set, and U is NEAR_INFINITY if \f$r^2 = 0\f$ or
  \f$r^2 < r_{hs}^2\f$, otherwise \f$4\epsilon (s^6)(s^6 - 1)\f$ with
  \f$s^2 = \sigma^2/r^2\f$ (i.e., in the same order as the models).

  Screened Coulomb:
  NEAR_INFINITY if \f$r^2 < r_{hs}^2\f$, otherwise
  \f$q_iq_j\chi T(r^2/r_{max}/r_{max})\f$ with the table T if not NULL,
  or \f$q_iq_j\chi erfc(\alpha r)/r\f$.
 */
struct PairTerms {
  bool lj = false;
  double lj_sigma_squared = 0.;
  double lj_four_epsilon = 0.;
  double lj_hard_sphere_squared = 0.;
  bool lj_shift = false;
  double lj_energy_shift = 0.;
  bool lj_force_shift = false;
  double lj_force_shift_value = 0.;
  double lj_cutoff = 0.;
  bool coulomb = false;
  double coulomb_prefactor = 0.;
  double coulomb_hard_sphere_squared = 0.;
  double coulomb_alpha = 0.;
  double coulomb_max_cutoff = 0.;
  const Table1D * coulomb_table = NULL;

  /// Return the energy for the squared distance, with the same operations
  /// as the models that set the terms.
  double energy(const double squared_distance) const;

  /// Return the Lennard-Jones term.
  double lj_energy(const double squared_distance) const;

  /// Return the Coulomb term.
  double coulomb_energy(const double squared_distance) const;

  /// Return true if the terms have the same form (i.e., the same terms, the
  /// same shifts and the same table), but possibly different parameters.
  bool is_same_form(const PairTerms& terms) const;
};

class ModelTwoBody : public Model {
 public:
  ModelTwoBody();

  double compute(
    const ModelParams& model_params,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const int group_index,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const ModelParams& model_params,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const ModelParams& model_params,
    const Select& selection,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const Select& selection,
    const int group_index,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    VisitModel * visitor) override;

  double compute(
    const Select& selection,
    Configuration * config,
    VisitModel * visitor) override;

  /**
    Compute the energies of num pairs of sites that all have the same two
    types, given their squared distances.
    This is an optimization for visitors that first compute many squared
    distances (e.g., VisitModelFlat).
    The default calls Model::energy for each pair.
    Derived classes may override this with a loop that does not branch, which
    compilers may vectorize, but must return the same energies as
    Model::energy to within floating point round-off.
    Derived classes of those must not inherit an override that is not theirs.
    The arrays of squared distances and energies must not overlap.
   */
  virtual void energies(
    const double * squared_distance,
    const int num,
    const int type1,
    const int type2,
    const ModelParams& model_params,
    double * energy);

  /**
    If the energy of the pair of site types is given by PairTerms, set the
    terms and return true. Otherwise, return false (the default).
    PairTerms::energy must be the same as Model::energy to within floating
    point round-off.
    As for energies, derived classes must not inherit an override that is not
    theirs.
   */
  virtual bool pair_terms(
    const int type1,
    const int type2,
    const ModelParams& model_params,
    PairTerms * terms) { return false; }

  int num_body() const override { return 2; }
  virtual ~ModelTwoBody();
  explicit ModelTwoBody(std::istream& istr) : Model(istr) {}

 protected:
  // Assert that the arrays given to energies do not overlap.
  static void assert_separate_(const double * squared_distance, const int num,
                               const double * energy);
};

}  // namespace feasst

#endif  // FEASST_SYSTEM_MODEL_TWO_BODY_H_
