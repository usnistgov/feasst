// This header is only for the implementation of visitors, and is not installed.

#ifndef FEASST_SYSTEM_VISIT_PAIRS_H_
#define FEASST_SYSTEM_VISIT_PAIRS_H_

#include <cmath>
#include <typeinfo>
#include <vector>
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/particle_factory.h"
#include "system/include/model_two_body.h"
#include "system/include/visit_model_inner.h"

// If every function of VisitPairs is inlined, then compilers keep its variables
// in registers.
#if defined(__GNUC__) || defined(__clang__)
  #define FEASST_ALWAYS_INLINE inline __attribute__((always_inline))
#elif defined(_MSC_VER)
  #define FEASST_ALWAYS_INLINE __forceinline
#else
  #define FEASST_ALWAYS_INLINE inline
#endif

namespace feasst {

/**
  Compute pairs of sites in the loops of visitors.

  This is the same as VisitModelInner::compute, with the same operations in the
  same order, except that the most common case is inlined in the loop and the
  variables that are the same for every pair are found only once.
  The most common case is the VisitModelInner base class in three dimensions,
  with or without an EnergyMap. The Domain may be cuboid or triclinic, and each dimension
  may or may not be periodic.
  All other cases call VisitModelInner::compute.

  In the most common case, the relative and pbc positions are not updated.
  Thus, do not use this for visitors that require them (e.g., three-body).

  The Configuration and ModelParams must not change during the lifetime of this
  object.
 */
class VisitPairs {
 public:
  FEASST_ALWAYS_INLINE VisitPairs(VisitModelInner * inner, const Configuration * config,
      const ModelParams& model_params, ModelTwoBody * model,
      const bool is_old_config, Position * relative, Position * pbc)
    : inner_(inner), config_(config), params_(model_params), model_(model),
      is_old_config_(is_old_config), relative_(relative), pbc_(pbc) {
    const Domain& domain = config->domain();
    // Derived classes of VisitModelInner override compute.
    is_simple_ = typeid(*inner) == typeid(VisitModelInner) &&
      inner->cutoff_index() >= 0 && domain.dimension() == 3;
    is_mapped_ = inner->is_energy_map() && !is_old_config;
    if (is_simple_) {
      lx_ = domain.side_length(0);
      ly_ = domain.side_length(1);
      lz_ = domain.side_length(2);
      is_periodic_x_ = domain.periodic(0);
      is_periodic_y_ = domain.periodic(1);
      is_periodic_z_ = domain.periodic(2);
      is_tilted_ = domain.is_tilted();
      xy_ = domain.xy();
      xz_ = domain.xz();
      yz_ = domain.yz();
      const SiteArrays& sites = config->particles().site_arrays();
      x_ = sites.x.data();
      y_ = sites.y.data();
      z_ = sites.z.data();
      types_ = sites.type.data();
      physicals_ = sites.is_physical.data();
      first_site_ = sites.first_site.data();
      cutoffs_ = model_params.select(inner->cutoff_index()).mixed_values().data();
    }
  }

  /// Set the first site of the following pairs.
  FEASST_ALWAYS_INLINE void set_site1(const int part1_index, const int site1_index) {
    // Often, this is in a loop over the second particle.
    if (part1_index == part1_index_ && site1_index == site1_index_) return;
    part1_index_ = part1_index;
    site1_index_ = site1_index;
    if (is_simple_) {
      const int index1 = first_site_[part1_index] + site1_index;
      is_physical1_ = physicals_[index1];
      x1_ = x_[index1];
      y1_ = y_[index1];
      z1_ = z_[index1];
      type1_ = types_[index1];
      cutoffs1_ = cutoffs_[type1_].data();
    }
  }

  /// Compute the interaction of the first site with the second site.
  FEASST_ALWAYS_INLINE void compute(const int part2_index, const int site2_index) {
    if (!is_simple_) {
      inner_->compute(part1_index_, site1_index_, part2_index, site2_index,
        config_, params_, model_, is_old_config_, relative_, pbc_);
      return;
    }
    inner_->set_interacted(0);
    const int index2 = first_site_[part2_index] + site2_index;
    if (!is_physical1_ || !physicals_[index2]) return;
    const double squared_distance = squared_distance_(
      x1_ - x_[index2], y1_ - y_[index2], z1_ - z_[index2]);
    const int type2 = types_[index2];
    const double cutoff = cutoffs1_[type2];
    if (squared_distance <= cutoff*cutoff) {
      const double energy = model_->energy(squared_distance, type1_, type2,
                                           params_);
      inner_->add_energy_(energy);
      inner_->set_interacted(1);
      if (is_mapped_) {
        inner_->update_energy_map_(energy, part1_index_, site1_index_, type1_,
          part2_index, site2_index, type2, squared_distance, *config_);
      }
    } else if (site1_index_ == 0 && site2_index == 0) {
      inner_->update_skip_particle_(squared_distance, cutoff, type1_, type2,
                                    params_);
    }
  }

 private:
  VisitModelInner * inner_;
  const Configuration * config_;
  const ModelParams& params_;
  ModelTwoBody * model_;
  const bool is_old_config_;
  Position * relative_;
  Position * pbc_;
  bool is_simple_;
  bool is_mapped_;
  double lx_ = 0., ly_ = 0., lz_ = 0., xy_ = 0., xz_ = 0., yz_ = 0.;
  bool is_periodic_x_ = false, is_periodic_y_ = false, is_periodic_z_ = false;
  bool is_tilted_ = false;
  const std::vector<double> * cutoffs_ = nullptr;

  // contiguous arrays of all sites (see SiteArrays)
  const double * x_ = nullptr, * y_ = nullptr, * z_ = nullptr;
  const int * types_ = nullptr, * first_site_ = nullptr;
  const char * physicals_ = nullptr;

  // the first site
  int part1_index_ = -1, site1_index_ = -1, type1_ = -1;
  bool is_physical1_ = false;
  double x1_ = 0., y1_ = 0., z1_ = 0.;
  const double * cutoffs1_ = nullptr;

  // Return the squared distance of the separation with the minimum image
  // convention, with the same operations in the same order as Domain::wrap_opt
  // and Domain::wrap_triclinic_opt.
  FEASST_ALWAYS_INLINE double squared_distance_(double dx, double dy, double dz) const {
    if (is_tilted_) {
      if (is_periodic_z_) {
        const double num_wrap = std::rint(dz/lz_);
        dz -= num_wrap*lz_;
        dy -= num_wrap*yz_;
        dx -= num_wrap*xz_;
      }
      if (is_periodic_y_) {
        const double num_wrap = std::rint(dy/ly_);
        dy -= num_wrap*ly_;
        dx -= num_wrap*xy_;
      }
      if (is_periodic_x_) dx -= lx_*std::rint(dx/lx_);
      return dz*dz + (dx*dx + dy*dy);
    }
    if (is_periodic_x_) dx -= lx_*std::rint(dx/lx_);
    if (is_periodic_y_) dy -= ly_*std::rint(dy/ly_);
    if (is_periodic_z_) dz -= lz_*std::rint(dz/lz_);
    return dx*dx + dy*dy + dz*dz;
  }
};

}  // namespace feasst

#endif  // FEASST_SYSTEM_VISIT_PAIRS_H_
