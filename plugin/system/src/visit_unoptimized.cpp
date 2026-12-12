// This is the reference for VisitModel::check_unoptimized. Do not optimize.
#include <typeinfo>
#include "math/include/position.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/select.h"
#include "system/include/model_two_body.h"
#include "system/include/visit_model_inner.h"
#include "system/src/visit_unoptimized.h"

namespace feasst {

namespace {

// The same as VisitModelInner::compute in version 0.25.21.
double pair_energy(const int part1_index, const int site1_index,
    const int part2_index, const int site2_index, const int cutoff_index,
    const Configuration& config, const ModelParams& model_params,
    ModelTwoBody * model, Position * position1, Position * position2,
    Position * relative, Position * pbc) {
  if (!config.select_site_is_physical(part1_index, site1_index) ||
      !config.select_site_is_physical(part2_index, site2_index)) {
    return 0.;
  }
  config.select_site_position(part1_index, site1_index, position1);
  config.select_site_position(part2_index, site2_index, position2);
  double squared_distance;
  config.domain().wrap_opt(*position1, *position2, relative, pbc,
                           &squared_distance);
  const int type1 = config.select_site_type(part1_index, site1_index);
  const int type2 = config.select_site_type(part2_index, site2_index);
  const double cutoff =
    model_params.select(cutoff_index).mixed_values()[type1][type2];
  if (squared_distance > cutoff*cutoff) {
    return 0.;
  }
  return model->energy(squared_distance, type1, type2, model_params);
}

}  // namespace

double unoptimized_energy(VisitModelInner * inner, ModelTwoBody * model,
    const ModelParams& model_params, const Configuration& config,
    const int group_index) {
  // Derived classes of VisitModelInner have their own energy of a pair.
  const VisitModelInner& inner_ref = *inner;
  const bool is_base_inner = typeid(inner_ref) == typeid(VisitModelInner);
  Position relative(config.dimension()), pbc(config.dimension());
  Position position1, position2;
  double energy = 0.;
  inner->set_energy(0.);
  const Select& selection = config.group_select(group_index);
  for (int select1_index = 0;
       select1_index < selection.num_particles() - 1;
       ++select1_index) {
    const int part1_index = selection.particle_index(select1_index);
    for (int select2_index = select1_index + 1;
         select2_index < selection.num_particles();
         ++select2_index) {
      const int part2_index = selection.particle_index(select2_index);
      for (const int site1_index : selection.site_indices(select1_index)) {
        for (const int site2_index : selection.site_indices(select2_index)) {
          if (is_base_inner) {
            energy += pair_energy(part1_index, site1_index, part2_index,
              site2_index, inner->cutoff_index(), config, model_params, model,
              &position1, &position2, &relative, &pbc);
          } else {
            inner->compute(part1_index, site1_index, part2_index, site2_index,
              &config, model_params, model, false, &relative, &pbc);
          }
        }
      }
    }
  }
  if (is_base_inner) {
    return energy;
  }
  return inner->energy();
}

}  // namespace feasst
