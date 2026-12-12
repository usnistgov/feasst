// This header is only for the implementation of visitors, and is not installed.

#ifndef FEASST_SYSTEM_VISIT_UNOPTIMIZED_H_
#define FEASST_SYSTEM_VISIT_UNOPTIMIZED_H_

namespace feasst {

class Configuration;
class ModelParams;
class ModelTwoBody;
class VisitModelInner;

/**
  Return the two-body energy between all different particles in a group, from a
  simple loop over all pairs of sites, as VisitModel in version 0.25.21.

  This is the reference for VisitModel::check_unoptimized.
  Do not optimize it, and do not share code with VisitPairs, VisitAllSites or
  the visitors that it checks.

  The energy of the inner is changed. The inner must not have an EnergyMap.
 */
double unoptimized_energy(VisitModelInner * inner, ModelTwoBody * model,
  const ModelParams& model_params, const Configuration& config,
  const int group_index);

}  // namespace feasst

#endif  // FEASST_SYSTEM_VISIT_UNOPTIMIZED_H_
