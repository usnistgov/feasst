#ifndef FEASST_OPT_LJ_VISIT_MODEL_FLAT_H_
#define FEASST_OPT_LJ_VISIT_MODEL_FLAT_H_

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "system/include/visit_model.h"
#include "system/include/model_two_body.h"

namespace feasst {

class ModelTwoBody;
class Table1D;
class Domain;
class Particle;

/**
  Compute isotropic two-body interactions in three dimensions from flat
  copies of the positions of the sites, in contiguous arrays, with simple
  loops over these arrays instead of by visiting each pair of sites through
  the Configuration.
  This is intended for fluids (e.g., water) and for mobile particles in
  rigid particles (e.g., an adsorbate in a MOF or zeolite framework).

  Rigid particles (optional) are all particles of the rigid_particle_type,
  which are assumed to not move.
  The coordinates of their sites are cached once, and the energy of a
  mobile site with the rigid sites is computed as follows.

  1. The rigid sites are sorted into cells, and only the sites in rows of
     cells that may be within the cutoff are considered.
     Thus, the cost does not increase with the number of rigid sites.
     The cells are not used (i.e., all sites are considered) if a dimension
     is not periodic or if the cutoff is too large for the domain.
  2. The squared distances to these sites are computed in a loop without
     branches or dependence between iterations, which compilers may vectorize
     without fast-math flags.
     With GCC and glibc on x86-64, AVX2 is chosen at run time if available.
     Otherwise, the compiler must be allowed to use an instruction set with
     vectorized rounding (e.g., "-march=native", or at least "-msse4.1", on
     x86).
  3. If the Model gives PairTerms (ModelTwoBody::pair_terms) of the same form
     for the mobile site type with each rigid site type (e.g.,
     LennardJones, LennardJonesForceShift, ChargeScreened, or a
     ModelTwoBodyFactory of these), then the parameters of the terms are
     stored for each rigid site, the squared distances within the cutoff
     are selected, and their energies are computed in loops without
     branches.
     Otherwise, the squared distances within the cutoff are given to
     ModelTwoBody::energies for each rigid site type.
     Thus, any isotropic ModelTwoBody is supported.

  The cached rigid sites are used only while the rigid particles have the
  same revisions (see Configuration::particle_revision), the number of rigid
  particles and the Domain are the same, and the group is the same.
  Otherwise, they are cached again.
  Thus, the rigid particles may change in any way (e.g., an accepted trial,
  or a change of the Domain without change_volume) without giving wrong
  energies.

  If rigid_energy_cache is true, the energy with the rigid particles is also
  remembered for the last two positions of each mobile particle.
  Because the rigid particles do not move, this energy depends only on the
  positions and types of the sites of the particle.
  Thus, for example, the energy of the old position in a translation, or of
  a particle that is removed, is not computed again.
  The remembered energy is only used if the positions and types are exactly
  the same, and only if the energies of all of its site types with the
  rigid sites are given by PairTerms (otherwise, the energy may also depend
  on something else, such as the model index of ModelExpanded).
  It is forgotten if the rigid sites are cached again, if the Model or
  ModelParams are not the same objects, if the ModelParams change (see
  ModelParams::revision), or after precompute (e.g., a Model computed its
  parameters again).

  Interactions between mobile particles (mobile_pairs, the default) are
  computed from copies of the positions of the mobile sites, with one array
  for each site type, in blocks by particle index.
  For a selected site, only the arrays of the site types that it interacts
  with are visited, in the same loops as for the rigid sites (without
  cells).
  For each pair of site types, the Model is asked for PairTerms.
  A term with parameters that make it zero (e.g., a Lennard-Jones epsilon of
  zero, or a product of charges of zero) is not computed, and the pair of
  site types is skipped if all of its terms are zero.
  For example, for TIP4P water, an oxygen only visits the oxygens (with
  Lennard-Jones only), and a hydrogen or the M site only visits the
  hydrogens and M sites (with Coulomb only).
  If the Model does not give PairTerms, the squared distances within the
  cutoff are given to ModelTwoBody::energies, as for the rigid sites.
  Before the copies are used, those of each particle that changed since
  they were made (see Configuration::particle_revision) are made again.
  Thus, the copies are always the same as the Configuration, including,
  for example, particles that were added, removed, moved or made unphysical
  in an earlier stage of a trial with more than one stage.
  Usually, only the particles in the last few changes are compared (see
  Configuration::particles_changed_since).
  For more than one selected particle, the interactions between the selected
  particles and with the other mobile particles are computed as in
  VisitModel.
  These interactions are skipped entirely if all of their cutoffs are zero.

  If pair_energies is true (the default), the energy of each pair of mobile
  particles is also stored in a matrix, so that the energy of a particle
  that did not change (e.g., the old position in a translation, or a
  particle that is removed) is the sum of its row, instead of computed
  again.
  The row of a particle is stored when its energy is computed, for all of
  its sites even if only some are selected (e.g., without the anchor of
  TrialParticlePivot).
  The energy of some of the sites of a particle that did not change is the
  sum of its row less the energy of its other sites, which is computed.
  When a particle moves and its energy is computed, its previous row (if it
  is valid) and positions are kept, so that if it returns to exactly the
  same positions (e.g., the trial was rejected), its previous row is used
  again.
  A particle that is removed has a row of zeros.
  A particle that is added is computed while it is still a ghost (e.g.,
  PerturbAdd with delay_add), so its row is kept, and used if it is added
  at the same positions.
  The kept rows are no longer used after another particle changes.
  Any other change (e.g., of more than one particle at once, or of a
  particle that is not then computed) makes all rows invalid, and each is
  computed again when it is needed.
  The rows are also invalid after the Model or ModelParams change (as for
  rigid_energy_cache), or after the Domain changes.
  The pair energies are only used for the group of the entire Configuration,
  if every pair of site types is given by PairTerms (so that the energy
  depends only on the positions and types of the sites), and if there are
  no more than 4096 particle indices (including ghosts).
  Thus, the energy of a particle is the same as computed again to within
  floating point round-off, because the pair energies are summed in a
  different order.

  This visitor may replace VisitModel (e.g., VisitModelCutoffOuter) for a
  fluid, without rigid particles, for example:

  \code
  Potential Model=ModelTwoBodyFactory models=LennardJones,ChargeScreened \
    erfc_table_size=2e4 VisitModel=VisitModelFlat
  \endcode

  It may also be used as an OptPotential that is checked against a Potential
  with the default VisitModel, for example:

  \code
  Configuration [...] particle_type=fluid:[...],mof:[...] \
    add_num_mof_particles=1
  Let [LJ]=Potential Model=LennardJones
  [LJ]
  Opt[LJ] VisitModel=VisitModelFlat rigid_particle_type=mof
  \endcode

  With Ewald, use the same potentials as OptPotential, with this visitor for
  the real space part, and add them before ZeroBackground, for example:

  \code
  Potential VisitModel=Ewald alpha=[...] kmax_squared=[...]
  Potential Model=ModelTwoBodyFactory models=LennardJones,ChargeScreened \
    erfc_table_size=2e4 VisitModel=VisitModelCutoffOuter
  Potential Model=ChargeScreenedIntra VisitModel=VisitModelBond
  Potential Model=ChargeSelf
  Potential VisitModel=LongRangeCorrections
  OptPotential VisitModel=Ewald alpha=[...] kmax_squared=[...]
  OptPotential Model=ModelTwoBodyFactory models=LennardJones,ChargeScreened \
    erfc_table_size=2e4 VisitModel=VisitModelFlat \
    rigid_particle_type=mof
  OptPotential Model=ChargeScreenedIntra VisitModel=VisitModelBond
  OptPotential Model=ChargeSelf
  OptPotential VisitModel=LongRangeCorrections
  ZeroBackground
  [...]
  CheckEnergy trials_per_update=1e5 decimal_places=8
  \endcode

  The energy is the same as given by VisitModel, with the following caveats.

  1. The order of summation is different, so the energies agree to within
     floating point round-off (e.g., a relative difference of about 1e-13)
     and are not bitwise identical.
     The summation order is fixed in the source code, and therefore does not
     depend on the vector width.

  2. The periodic image is found by multiplication with the inverse of the
     side length instead of division.
     This may only select a different image when a separation is within
     round-off of half the periodic length, which is beyond the cutoff when
     the minimum image convention applies.

  3. Pairs of site types with a cutoff of exactly zero are skipped, while
     VisitModel computes them if the two sites are at exactly the same
     position.

  4. Terms that are zero between mobile sites (see above) are skipped, while
     VisitModel gives NEAR_INFINITY for them within the hard sphere of the
     model (e.g., ChargeScreened gives NEAR_INFINITY within its
     hard_sphere_threshold even if a charge is zero, and LennardJones if the
     two sites are at exactly the same position).
     Thus, the energy only differs for overlaps of sites without these
     terms. For TIP4P water, an oxygen and a hydrogen of different molecules
     within 0.2 Angstrom (the default hard_sphere_threshold) would also
     have oxygens within about 1.2 Angstrom, with a Lennard-Jones energy of
     about 4e5 kJ/mol.

  If a rigid particle is in the selection (e.g., it was perturbed, added
  or removed), then the entire computation is given to VisitModel and the
  cached coordinates are updated before they are used again.

  The cached coordinates that are still valid are compared against the
  Configuration in check().
  EnergyMap and derived classes of VisitModelInner are not supported.
 */
class VisitModelFlat : public VisitModel {
 public:
  //@{
  /** @name Arguments
    - rigid_particle_type: name of the particle type of the rigid particles
      (e.g., a framework). If empty (the default), there are no rigid
      particles, and all particles are mobile.
    - rigid_energy_cache: remember the energy with the rigid particles for
      the last two positions of each mobile particle (default: true).
    - mobile_pairs: compute the interactions between mobile particles from
      copies of their positions, as described above (default: true).
    - pair_energies: if mobile_pairs, store the energy of each pair of
      mobile particles, as described above (default: true).
    - VisitModel arguments.
   */
  explicit VisitModelFlat(argtype args);
  explicit VisitModelFlat(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  using VisitModel::compute;

  void precompute(Configuration * config, ModelParams * params) override;
  void compute(
      ModelTwoBody * model,
      const ModelParams& model_params,
      Configuration * config,
      const int group_index = 0) override;
  void compute(
      ModelTwoBody * model,
      const ModelParams& model_params,
      const Select& selection,
      Configuration * config,
      const int group_index = 0) override;
  void finalize(const Select& select, Configuration * config) override;
  void change_volume(const double delta_volume, const int dimension,
                     Configuration * config) override;
  void check(const Configuration& config) const override;
  void synchronize_(const VisitModel& visit, const Select& perturbed) override;

  /// Return the number of rigid sites that are currently cached.
  /// This is zero until the first computation.
  int num_cached_sites() const { return static_cast<int>(x_.size()); }

  /// Return the number of energies of a particle with the mobile particles
  /// that were given by the sum of its stored pair energies (for testing).
  int64_t num_pair_sums() const { return num_pair_sums_; }

  /// Return the number of times that the stored pair energies of a particle
  /// were restored after it returned to its previous positions (e.g., in a
  /// rejected trial).
  int64_t num_pair_restores() const { return num_pair_restores_; }

  /// Return the number of times that all stored pair energies became
  /// invalid.
  int64_t num_pair_invalidations() const { return num_pair_invalidations_; }

  std::shared_ptr<VisitModel> create(std::istream& istr) const override {
    return std::make_shared<VisitModelFlat>(istr); }
  std::shared_ptr<VisitModel> create(argtype * args) const override {
    return std::make_shared<VisitModelFlat>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit VisitModelFlat(std::istream& istr);
  // For mapper only. Does not use factories of other plugins, which may not
  // yet be initialized when this plugin is loaded.
  VisitModelFlat() : VisitModel() {
    class_name_ = "VisitModelFlat"; }
  virtual ~VisitModelFlat() {}

  //@}
 protected:
  bool is_all_pairs_() const override { return true; }

 private:
  std::string rigid_particle_type_name_;
  int rigid_particle_type_ = -1;
  bool rigid_energy_cache_ = true;
  bool mobile_pairs_ = true;

  bool pair_energies_ = true;

  // The following are temporary and not serialized.

  // Copies of the positions of the mobile sites in the group, with one array
  // for each site type, in blocks of the same size for each particle index,
  // including ghosts and the rigid particles. The k-th site of the type in a
  // particle is in entry k of its block. Entries that are not physical sites
  // of mobile particles in the group are NaN, so that they are never within
  // a cutoff.
  struct TypeCopies {
    int block = 0;
    std::vector<double> x, y, z;
    std::vector<int> owner;  // the particle index of each entry
  };
  bool mobile_ready_ = false;
  int num_parts_ = 0;
  int copies_num_types_ = 0;
  int slots_per_particle_ = 0;
  std::vector<TypeCopies> copies_;
  std::vector<int> copy_types_, slot_offset_;
  mutable std::vector<int> slot_count_;
  // The revision of each particle when it was copied, and of the
  // Configuration when all copies were last compared.
  std::vector<uint64_t> mobile_revisions_;
  uint64_t mobile_revision_ = 0;
  std::vector<int> changed_;
  std::vector<double> copy_old_, copy_new_;
  // work space
  std::vector<double> mobile_r2_, mobile_sel_r2_, mobile_en_, mobile_lj_,
                      mobile_coulomb_;
  std::vector<int> mobile_sel_;

  // How a pair of site types interacts between mobile particles: not at all,
  // with the (non-zero) PairTerms, or with ModelTwoBody::energies.
  enum MobileKind { SKIP = 0, TERMS = 1, GENERIC = 2 };
  struct MobileTerms {
    int kind = SKIP;
    bool lj = false, coulomb = false;
    double cutoff_squared = -1.;
    PairTerms terms;
  };
  // For each pair of site types, type1*copies_num_types_ + type2, for the
  // epoch and the copies.
  std::vector<MobileTerms> mobile_terms_;
  int mobile_terms_epoch_ = -1;
  int mobile_terms_build_ = -1;
  int mobile_build_ = 0;
  bool mobile_terms_exact_ = false;

  // The energy of each pair of mobile particles, pair_[i*num_parts_ + j],
  // is valid for all j if pair_clean_[i].
  bool pairs_enabled_ = false;  // for the group and number of particles
  bool pair_ready_ = false;  // and the terms
  std::vector<double> pair_, row_;
  std::vector<char> pair_clean_;
  bool refresh_needed_ = false;
  // The row and copy of a particle before it moved (backup_), or of a ghost
  // that may be added (pending_).
  struct PairBackup {
    int part = -1;
    std::vector<double> row, copy;
  };
  PairBackup backup_, pending_;
  std::vector<int> physical_changes_, unselected_;
  int64_t num_pair_sums_ = 0, num_pair_restores_ = 0,
          num_pair_invalidations_ = 0;

  // Cache of the physical rigid sites in the group of the Potential,
  // sorted by cell. The sites of cell c are [cell_begin_[c], cell_begin_[c+1])
  // The cell of fractional coordinates (sx, sy, sz) in [0, 1) is
  // ix + num_cell_[0]*(iy + num_cell_[1]*iz), where ix = int(sx*num_cell_[0])
  // The cache is valid while the rigid particles have the same revisions,
  // their number and the domain are the same (see is_cache_valid_).
  bool rebuild_ = true;
  int cache_group_index_ = -1;
  std::vector<int> rigid_parts_;
  std::vector<uint64_t> rigid_revisions_;
  int rigid_num_ = 0;
  std::array<double, 9> cache_box_;
  std::vector<double> x_, y_, z_;
  std::vector<int> type_;
  std::vector<int> cache_part_index_, cache_site_index_;
  std::vector<int> num_cell_, cell_begin_;
  // site types of the rigid particles, and of all other particle types.
  std::vector<int> rigid_site_types_, mobile_site_types_;

  // The energy of a particle with the rigid particles at its last two
  // positions. It is valid only if the epoch is the current epoch.
  struct Memo {
    int epoch = -1;
    int particle_type = -1;
    int recent = 0;
    bool valid[2] = {false, false};
    double energy[2] = {0., 0.};
    std::vector<double> coord[2];
  };
  std::vector<Memo> memo_;
  int memo_epoch_ = 0;
  // The Model and ModelParams of the epoch, and the revision of the latter.
  const ModelTwoBody * memo_model_ = NULL;
  const ModelParams * memo_model_params_ = NULL;
  uint64_t memo_params_revision_ = 0;

  // work space
  std::vector<int> segment_begin_, segment_end_;
  std::vector<double> r2_, en_, cutoff_squared_, coord_;
  std::vector<std::vector<double> > r2_type_;
  std::vector<int> num_type_;
  std::vector<int> mobile_, rigid_;

  void build_cache_(const Configuration& config, const int group_index,
                    const ModelParams& model_params);
  bool is_cache_valid_(const Configuration& config,
                       const int group_index) const;
  // Start a new epoch if the Model or ModelParams changed.
  void check_epoch_(const ModelTwoBody * model,
                    const ModelParams& model_params);
  // Cache the rigid sites if needed, and check the epoch.
  void prepare_(const Configuration& config, const int group_index,
                const ModelTwoBody * model, const ModelParams& model_params);
  bool is_rigid_in_(const Select& select,
                        const Configuration& config) const;
  bool is_mobile_interacting_(const int site_type,
                              const ModelParams& model_params) const;
  // Find the ranges of cached sites that may be within the distance of the
  // position.
  void segments_(const double xi, const double yi, const double zi,
                 const double distance, const Configuration& config);
  void add_cells_(const int cell_begin, const int cell_end);
  template <bool TILTED>
  double site_rigid_energy_(const int part_index, const int site_index,
                                const Configuration& config,
                                ModelTwoBody * model,
                                const ModelParams& model_params);
  double site_rigid_energy_(const int part_index, const int site_index,
                                const Configuration& config,
                                ModelTwoBody * model,
                                const ModelParams& model_params);
  // Copy the positions of all mobile sites.
  void build_mobile_(const Configuration& config);
  // Copy those that changed. If the particle refresh_part changed, its row of
  // pair energies is computed next (see refresh_needed_).
  void sync_mobile_(const Configuration& config, const int refresh_part);
  // The copies of a particle expected from the Configuration, as x, y, z of
  // each slot. Return false if the particle does not fit in the copies.
  // If as_present, a ghost is copied as if it were not a ghost.
  bool expected_copy_(const Configuration& config, const int part_index,
                      std::vector<double> * copy,
                      const bool as_present = false) const;
  void stored_copy_(const int part_index, std::vector<double> * copy) const;
  void store_copy_(const int part_index, const std::vector<double>& copy);
  // Find the MobileTerms for the epoch.
  void prepare_mobile_terms_(const Configuration& config,
                             ModelTwoBody * model,
                             const ModelParams& model_params);
  void invalidate_pairs_();
  void write_pair_row_(const int part_index, const double * row);
  // The energy of a site with the copies of type2 of particles with index of
  // at least first_part, except exclude_part.
  // If row is not NULL, the energy with each particle is added to it.
  template <bool TILTED>
  double type_energy_(const double xi, const double yi, const double zi,
                      const int type1, const int type2, const int first_part,
                      const int exclude_part, ModelTwoBody * model,
                      const ModelParams& model_params, const Domain& domain,
                      double * row);
  // The energy of the sites of a particle with the copies of particles with
  // index of at least first_part, except itself.
  double particle_mobile_energy_(const Particle& part,
    const std::vector<int>& site_indices, const int part_index,
    const int first_part, const Configuration& config, ModelTwoBody * model,
    const ModelParams& model_params, double * row);
  template <bool TILTED>
  double particle_mobile_energy_(const Particle& part,
    const std::vector<int>& site_indices, const int part_index,
    const int first_part, const Configuration& config, ModelTwoBody * model,
    const ModelParams& model_params, double * row);
  bool is_absent_(const int part_index) const;

  // The parameters of the PairTerms of a mobile site type with each
  // rigid site, in the order of the cached sites, for the epoch.
  struct FusedParams {
    int epoch = -1;
    bool supported = false;
    bool lj = false, lj_shift = false, lj_force_shift = false;
    bool coulomb = false;
    const Table1D * table = NULL;
    double coulomb_max_cutoff = 0., coulomb_alpha = 0.;
    double coulomb_hard_sphere_squared = 0.;
    std::vector<double> cutoff_squared, sigma_squared, four_epsilon;
    std::vector<double> hard_sphere_squared, r2min, shift, force_shift;
    std::vector<double> cutoff, prefactor;
  };
  std::vector<FusedParams> fused_;
  std::vector<double> sel_r2_, lj_en_, coulomb_en_;
  std::vector<int> sel_index_;
  // Return the parameters for the site type, or NULL if not supported.
  const FusedParams * fused_params_(const int type1, ModelTwoBody * model,
                                    const ModelParams& model_params);
  template <bool TILTED>
  double fused_energy_(const double xi, const double yi, const double zi,
                       const FusedParams& params, const Configuration& config);
};

}  // namespace feasst

#endif  // FEASST_OPT_LJ_VISIT_MODEL_FLAT_H_
