// This header is only for the implementation of visitors, and is not installed.

#ifndef FEASST_SYSTEM_VISIT_ALL_SITES_H_
#define FEASST_SYSTEM_VISIT_ALL_SITES_H_

#include <vector>

namespace feasst {

class Configuration;
class ModelParams;
class ModelTwoBody;
class VisitModelInner;

/**
  Return true if VisitSiteList gives the same energy as VisitPairs, which
  requires three dimensions and the VisitModelInner base class.
 */
bool use_visit_site_list(const VisitModelInner& inner,
  const Configuration& config);

/**
  As above, but for VisitAllSites, which also requires the group of all sites.
  Also return false if most particles are ghosts, which would be slower.
 */
bool use_visit_all_sites(const VisitModelInner& inner,
  const Configuration& config, const int group_index);

/**
  Compute the interactions of the sites of one particle with all sites of the
  other particles, from the contiguous arrays of sites (see SiteArrays).

  First, the squared distances with all sites, including ghosts, are computed in
  a loop that is vectorized, and those that interact are selected.
  Then, their energies are computed by ModelTwoBody::energies for each pair of
  site types, which is also vectorized for some models.

  The energies are the same as VisitPairs to within floating point round-off,
  because the order of the sum and the operations may be different.
 */
class VisitAllSites {
 public:
  VisitAllSites(VisitModelInner * inner, const Configuration& config,
    const ModelParams& model_params, ModelTwoBody * model,
    /// If true, do not add the interactions to the EnergyMap.
    const bool is_old_config,
    /// If true, skip particles as described in VisitModelCutoffOuter.
    const bool skip = false);

  /// Compute the interactions with all other particles that have an index of
  /// at least first_part2.
  void compute(const int part1_index, const std::vector<int>& site1_indices,
    const int first_part2 = 0);

 private:
  VisitModelInner * inner_;
  const Configuration& config_;
  const ModelParams& params_;
  ModelTwoBody * model_;
  const bool is_mapped_;
  const bool skip_;
};

/**
  Compute the interactions of one site with a list of sites, which are given by
  their indices in SiteArrays (e.g., from cells).
  The coordinates are gathered from SiteArrays, and then the energies are
  computed in the same way as VisitAllSites.
 */
class VisitSiteList {
 public:
  VisitSiteList(VisitModelInner * inner, const Configuration& config,
    const ModelParams& model_params, ModelTwoBody * model,
    /// If true, do not add the interactions to the EnergyMap.
    const bool is_old_config);

  /// Skip the sites in the list that are in the same particle as index1.
  void compute(const int index1, const int * list, const int num_list) const;

 private:
  VisitModelInner * inner_;
  const Configuration& config_;
  const ModelParams& params_;
  ModelTwoBody * model_;
  const bool is_mapped_;
};

}  // namespace feasst

#endif  // FEASST_SYSTEM_VISIT_ALL_SITES_H_
