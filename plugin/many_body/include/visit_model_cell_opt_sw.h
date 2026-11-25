#ifndef FEASST_MANY_BODY_VISIT_MODEL_CELL_OPT_SW_H_
#define FEASST_MANY_BODY_VISIT_MODEL_CELL_OPT_SW_H_

#include <array>
#include <cstdint>
#include <memory>
#include <vector>
#include "system/include/visit_model_cell.h"

namespace feasst {

class Particle;
class Site;
class StillingerWeber;

/**
  Optimize VisitModelCell for the energy of a single site that interacts with
  the StillingerWeber model, as required for single-particle trials
  (e.g., translation, insertion and deletion of mW water).

  VisitModelCell records every pair of sites that neighbor the selected
  site, and every pair of those neighbors with their own neighbors, and then
  searches all pairs of these pairs for those that share a site.
  This search scales as the square of the number of pairs.
  Instead, this visitor enumerates the triplets by their central site.
  For a selected site, \f$i\f$, with neighbors, \f$j\f$, within the cutoff,
  the energy is the sum of the following.

  1. The two-body energy of each \f$j\f$ with \f$i\f$.
  2. The three-body energy of each pair of neighbors, \f$j < k\f$, with \f$i\f$
     as the central site.
  3. For each \f$j\f$ as the central site, the three-body energy of \f$i\f$
     with each neighbor of \f$j\f$, \f$k \ne i\f$.

  These are the same triplets as computed by VisitModelCell.
  For this, the coordinates of the sites in the cells that neighbor \f$i\f$
  and each \f$j\f$ are first copied once into contiguous arrays.
  Then, for each central site, the separations to all of these sites are
  computed in a loop without branches or dependence between iterations, which
  compilers may vectorize without fast-math flags (e.g., with "-march=native"
  on x86).
  The radial part of the three-body term is computed once for each pair.

  This visitor is intended as an OptPotential that is checked against a
  Potential with VisitModel or VisitModelCell, for example:

  \code
  Let [SW]=Potential Model=StillingerWeber group=fluid
  [SW]
  Opt[SW] VisitModel=VisitModelCellOptSW cell_group=fluid sw_table_size=1e4
  \endcode

  The energy is the same as VisitModelCell to within floating point round-off
  because the order of operations is different.

  If central_sums is true, then the third part above is not computed by
  finding the neighbors, \f$k\f$, of each \f$j\f$.
  With the unit vector from \f$j\f$ to \f$k\f$, \f$\hat{u}_{jk}\f$, and
  the radial part of the three-body term, \f$g_{jk}\f$,
  \f$\sum_k g_{jk}(\hat{u}_{ji}\cdot\hat{u}_{jk} - \cos\theta_0)^2 =
  \hat{u}_{ji}^T Q_j \hat{u}_{ji} - 2\cos\theta_0 \hat{u}_{ji}\cdot v_j +
  \cos^2\theta_0 s_j\f$,
  where the sums over the neighbors of \f$j\f$,
  \f$s_j=\sum_k g_{jk}\f$, \f$v_j=\sum_k g_{jk}\hat{u}_{jk}\f$ and
  \f$Q_j=\sum_k g_{jk}\hat{u}_{jk}\hat{u}_{jk}^T\f$,
  do not depend on \f$i\f$ after its own term is subtracted.
  These sums are stored for each site, with a copy of the position that they
  were computed for, and are updated in finalize when a trial is accepted.
  Thus, only the neighbors of \f$i\f$ are found.
  The sums are computed from the Configuration in the first finalize, and
  again after every 100000 updates so that round-off does not accumulate, or
  if the model or its parameters change (see ModelParams::revision).
  They are compared against the Configuration in check().
  Until the sums are available (e.g., while a site in the cells is not
  physical), or if they are not supported (e.g., a particle with more than
  one site in the cells), the energy is computed as described above.

  The cells and the sums are used only if they are consistent with the
  Configuration, except for the selected particle.
  For this, the state of each particle (the position, type and physical
  status of each site in the group of the cells, and whether the particle is
  a ghost or in the group) is recorded with its revision (see
  Configuration::particle_revision) whenever the cells are updated (e.g.,
  finalize).
  Before the cells or sums are used, the particles that changed since (see
  Configuration::particles_changed_since) are compared with their recorded
  states.
  If another particle is not as recorded (e.g., it was changed in an earlier
  stage of a trial with more than one stage, by synchronization of Prefetch,
  or by the user), or the Domain changed, then the cells and sums are first
  made again from the Configuration.
  Thus, the energy is exact even when VisitModelCell would use outdated
  cells.

  Pairs at zero distance have the two-body energy (NEAR_INFINITY), and no
  three-body terms, as in StillingerWeber::energy3body.

  The computation is given to VisitModelCell in the following cases.

  - The selection is not a single site.
  - The Model is not StillingerWeber.
  - There is more than one site type among the selected site and the sites in
    the neighboring cells (StillingerWeber assumes that
    \f$\epsilon_{ijk} = \epsilon_{ij}\f$, which depends on the order of the
    sites if the types are different).
  - There is an EnergyMap.
 */
class VisitModelCellOptSW : public VisitModelCell {
 public:
  //@{
  /** @name Arguments
    - central_sums: store sums over the neighbors of each site to compute the
      three-body energy with that site as the central site (default: true).
    - VisitModelCell arguments.
   */
  explicit VisitModelCellOptSW(argtype args);
  explicit VisitModelCellOptSW(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  using VisitModelCell::compute;

  void precompute(Configuration * config, ModelParams * params) override;
  void compute(
      ModelThreeBody * model,
      const ModelParams& model_params,
      Configuration * config,
      const int group_index) override;
  void compute(
      ModelThreeBody * model,
      const ModelParams& model_params,
      const Select& selection,
      Configuration * config,
      const int group_index) override;
  void finalize(const Select& select, Configuration * config) override;
  void change_volume(const double delta_volume, const int dimension,
                     Configuration * config) override;
  void check(const Configuration& config) const override;
  void synchronize_(const VisitModel& visit, const Select& perturbed) override;

  /// Return true if the sums over the neighbors of each site are available.
  bool is_central_sums_ready() const { return sums_ready_; }

  std::shared_ptr<VisitModel> create(std::istream& istr) const override {
    return std::make_shared<VisitModelCellOptSW>(istr); }
  std::shared_ptr<VisitModel> create(argtype * args) const override {
    return std::make_shared<VisitModelCellOptSW>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit VisitModelCellOptSW(std::istream& istr);
  // For mapper only. Does not use factories of other plugins, which may not
  // yet be initialized when this plugin is loaded.
  VisitModelCellOptSW() : VisitModelCell() {
    class_name_ = "VisitModelCellOptSW"; }
  virtual ~VisitModelCellOptSW() {}

  //@}
 private:
  bool central_sums_ = true;

  // The following are temporary and not serialized.
  // Sums over the neighbors of each particle with one site in the cells.
  // For particle p, sums_[10*p] is s, followed by v (x, y, z) and
  // Q (xx, yy, zz, xy, xz, yz). The position that they were computed for is
  // px_[p], py_[p], pz_[p] if has_[p].
  bool sums_ready_ = false;
  bool sums_unsupported_ = false;
  int sums_type_ = -1;
  int num_updates_ = 0;
  std::vector<double> sums_, px_, py_, pz_;
  std::vector<char> has_;
  // The model and parameters of the last computation, and the revision of the
  // latter when the sums were computed.
  const StillingerWeber * sw_ = NULL;
  const ModelParams * sw_params_ = NULL;
  uint64_t sw_params_revision_ = 0;
  double sums_cutoff_ = -1.;
  // Neighbors of a position: particle index and squared distance, with the
  // unit vectors and radial parts below.
  std::vector<int> npart_;
  std::vector<double> nr2_;

  // The sums are no longer ready if the model or parameters changed.
  void remember_model_(const StillingerWeber * sw,
                       const ModelParams& model_params);
  void set_params_(const int type);

  // The recorded state of each particle when the cells and sums were last
  // known to be consistent with it, the revision of the particle, the
  // revision of the Configuration when all particles were as recorded, and
  // the Domain.
  bool state_ready_ = false;
  std::vector<std::vector<double> > state_;
  std::vector<uint64_t> state_revisions_;
  uint64_t state_revision_ = 0;
  std::array<double, 9> state_box_;
  std::vector<int> matched_;
  // work space for matches_
  mutable std::vector<int> candidates_;
  void snapshot_(const Configuration& config, const int part_index,
                 std::vector<double> * data) const;
  // Return true if the particle is in the recorded state (see snapshot_).
  bool is_as_recorded_(const Configuration& config, const int part_index,
                       const std::vector<double>& recorded) const;
  void record_(const Configuration& config, const int part_index);
  void record_all_(const Configuration& config);
  // Return true if all particles, except those excluded, are as recorded.
  // Add those that changed but are as recorded to matched, and set
  // is_excluded_changed if an excluded particle is not as recorded.
  bool matches_(const Configuration& config, const std::vector<int>& exclude,
                std::vector<int> * matched, bool * is_excluded_changed) const;
  // Same as above, but also update the revisions of the matched particles.
  bool is_consistent_(const Configuration& config,
                      const std::vector<int>& exclude);
  // Make the cells and sums again from the Configuration.
  void repair_(Configuration * config);
  // Repair if the particles, except those excluded, are not as recorded.
  void ensure_consistent_(Configuration * config,
                          const std::vector<int>& exclude);
  // Find the neighbors of a position from the stored positions.
  // Return false if a particle in the cells does not have a stored position.
  bool neighbors_(const double xc, const double yc, const double zc,
                  const int exclude_part, const Configuration& config);
  // Add (sign = 1) or subtract (sign = -1) the terms of a particle at a
  // position to the sums of its neighbors.
  // If added, also compute the sums of the particle.
  bool update_neighbors_(const double xc, const double yc, const double zc,
                         const int part, const double sign,
                         const Configuration& config);
  void rebuild_sums_(const Configuration& config, const Select * removed);
  void update_sums_(const Select& select, const Configuration& config);
  bool compute_with_sums_(const int part1_index, const Site& site1,
                          ModelThreeBody * model,
                          const ModelParams& model_params,
                          const Configuration& config);

  // The following are temporary work space and not serialized.
  // Sites in the neighboring cells: coordinates, particle index and cell.
  std::vector<double> x_, y_, z_;
  std::vector<int> part_, cell_;
  // A cell was already copied in this computation if its stamp is current.
  std::vector<int> cell_stamp_;
  int stamp_ = 0;
  // Separations from a central site to all of the sites above.
  std::vector<double> dx_, dy_, dz_, r2_;
  // Neighbors of the selected site: index of the site above, unit vector from
  // the selected site, and the radial part of the three-body term.
  std::vector<int> nindex_;
  std::vector<double> nux_, nuy_, nuz_, nrad_;

  // Copy the sites in the cells that were not already copied.
  // Return false if a site is not of the given type.
  bool copy_cells_(const std::vector<int>& cells, const int exclude_part,
                   const int type, const Configuration& config);
  template <bool TILTED>
  void separations_(const double xc, const double yc, const double zc,
                    const Configuration& config);
  void separations_(const double xc, const double yc, const double zc,
                    const Configuration& config);
};

}  // namespace feasst

#endif  // FEASST_MANY_BODY_VISIT_MODEL_CELL_OPT_SW_H_
