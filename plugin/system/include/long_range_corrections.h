
#ifndef FEASST_SYSTEM_LONG_RANGE_CORRECTIONS_H_
#define FEASST_SYSTEM_LONG_RANGE_CORRECTIONS_H_

#include <cstdint>
#include <memory>
#include <vector>
#include <string>
#include "system/include/visit_model.h"

namespace feasst {

class Configuration;

// HWH: determining number of sites of type is inefficient (order N)
/**
  These are the long range corrections assuming a 12-6 Lennard-Jones potential
  and that the radial distribution function is one beyond the cutoff.

  See Allen and Tildesley or Frenkel and Smit.

  \f$ U_{LRC} = \sum_i \sum_j U_{LRC}^{ij} = \sum_i \sum_j C_{ij} n_i n_j\f$

  where \f$i\f$ and \f$j\f$ are particle types i and j, \f$n\f$ are the number
  of sites of the given type, and the constant, C_{ij} is given by

  \f$C_{ij} = \frac{8\epsilon_{ij}\pi\sigma_{ij}^3}{3 V}\left[\frac{1}{3}\left(\frac{\sigma_{ij}}{r^c_{ij}}\right)^9 - \left(\frac{\sigma_{ij}}{r^c_{ij}}\right)^3\right]\f$

  which depends only on the LennardJones parameters.

  Only trials that change the number of sites of a type contribute to changes
  in energy.

  If a selection of sites are to be deleted, the energetic contribution of the
  selection may be computed as:

  \f$U_{with} - U_{without} \propto n_i n_j - (n_i-n_i^s)(n_j-n_j^s)\f$

  \f$U_{with} - U_{without} \propto n_i^s n_j + n_i n_j^s - n_i^s n_j^s\f$

  where the superscript s refers to the number of sites in the selection.

  If a selection is to be added, the energetic contribution of the selection
  may be computed as:

  \f$U_{with} - U_{without} \propto (n_i+n_i^s)(n_j+n_j^s) - n_i n_j\f$

  \f$U_{with} - U_{without} \propto n_i^s n_j + n_i n_j^s + n_i^s n_j^s\f$

  For the Mie potential,

  \f$C_{ij} = \left(\frac{n}{n-m}\right)\left(\frac{n}{m}\right)^{m/(n-m)} \frac{2\epsilon_{ij}\pi\sigma_{ij}^3}{(\lambda_a-3)V}\left[\frac{\lambda_a-3}{\lambda_r-3}\left(\frac{\sigma_{ij}}{r^c_{ij}}\right)^{\lambda_r-3} - \left(\frac{\sigma_{ij}}{r^c_{ij}}\right)^{\lambda_a-3}\right]\f$

  For efficiency, the part of \f$C_{ij}\f$ that does not depend on the
  volume is stored for each pair of site types, and computed again only if
  the mixed parameters of that pair change.
  Pairs of site types that cannot contribute (e.g., a type that is neither
  in the group nor in the selection) are skipped.
  The number of sites of each type is stored for each particle in the group,
  with the revision of the particle (see Configuration::particle_revision),
  and so are their totals.
  The totals are updated for the particles that changed since they were
  last updated (see Configuration::particles_changed_since), or else counted
  again.
  Thus, the numbers are always those of the Configuration, including any
  changes without finalize (e.g., sites that are not physical in an earlier
  stage of a trial).
  The stored numbers that are still used, and the totals if the
  Configuration did not change since they were updated, are compared with the
  Configuration in check().
  The energy is the same as without these optimizations, except that the
  numbers of sites are multiplied as floating point numbers, which does not
  overflow for more than 46340 sites of a type.
 */
class LongRangeCorrections : public VisitModel {
 public:
  LongRangeCorrections() { class_name_ = "LongRangeCorrections"; }

  /// Determinte if the Mie potential is used based on presence of ModelParam
  /// mie_lambda_a and mie_lambda_r.
  void precompute(Configuration * config, ModelParams * params) override;

  void compute(
      ModelOneBody * model,
      const ModelParams& model_params,
      const Select& selection,
      Configuration * config,
      const int group_index) override;
  void compute(
      ModelOneBody * model,
      const ModelParams& model_params,
      Configuration * config,
      const int group_index = 0) override;
  void check(const Configuration& config) const override;
  void serialize(std::ostream& ostr) const override;
  std::shared_ptr<VisitModel> create(std::istream& istr) const override {
    return std::make_shared<LongRangeCorrections>(istr);
  }
  std::shared_ptr<VisitModel> create(argtype * args) const override {
    return std::make_shared<LongRangeCorrections>();
  }
  explicit LongRangeCorrections(std::istream& istr);

 private:
  int mie_lambda_r_index_ = -1;
  int mie_lambda_a_index_ = -1;

  // temporary, and not serialized
  std::vector<int> num_of_site_type_;
  std::vector<int> select_types_;
  std::vector<int> present_types_, selected_types_;

  // The prefactor of each pair of site types, without the volume, and the
  // mixed parameters that it was computed for.
  struct PairPrefactor {
    bool valid = false;
    double epsilon, sigma, cutoff, lambda_r, lambda_a, prefactor;
  };
  std::vector<PairPrefactor> prefactors_;
  int num_types_ = 0;

  // The number of sites of each type for each particle index in the group
  // counts_group_, and the revision of the particle when they were counted.
  // The totals are the sums of the numbers of the particles in the group
  // (in_totals_), at the revision totals_revision_ of the Configuration.
  std::vector<std::vector<int> > particle_counts_;
  std::vector<uint64_t> particle_count_revisions_;
  std::vector<char> in_totals_;
  std::vector<int> totals_, changed_;
  uint64_t totals_revision_ = 0;
  int totals_num_types_ = 0;
  int counts_group_ = -1;
  void count_group_(const Configuration& config, const int group_index);
  // Count the sites of a particle again, and update the totals.
  void count_particle_(const Configuration& config, const Select& group,
                       const int part_index);

  // The mixed parameters of the current computation.
  const std::vector<std::vector<double> > * epsilon_ = NULL;
  const std::vector<std::vector<double> > * sigma_ = NULL;
  const std::vector<std::vector<double> > * cutoff_ = NULL;
  const std::vector<std::vector<double> > * lambda_r_ = NULL;
  const std::vector<std::vector<double> > * lambda_a_ = NULL;
  double volume_ = 0.;

  void prepare_(const Configuration& config, const ModelParams& model_params);
  double energy_(const int type1, const int type2);
};

inline std::shared_ptr<LongRangeCorrections> MakeLongRangeCorrections() {
  return std::make_shared<LongRangeCorrections>();
}

}  // namespace feasst

#endif  // FEASST_SYSTEM_LONG_RANGE_CORRECTIONS_H_
