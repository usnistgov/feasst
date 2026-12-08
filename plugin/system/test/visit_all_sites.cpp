#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/select.h"
#include "configuration/include/configuration.h"
#include "system/include/lennard_jones.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_cutoff_outer.h"

namespace feasst {

// VisitAllSites is not used with an energy_cutoff.
template <typename Visitor>
void compare_with_pairs(const Select& select, Configuration * config,
    double * sum) {
  LennardJones model;
  model.precompute(config, config->get_model_params());
  Visitor visit, pairs(argtype({{"energy_cutoff", "1e200"}}));
  visit.precompute(config, config->get_model_params());
  pairs.precompute(config, config->get_model_params());
  visit.compute(&model, config->model_params(), select, config, 0);
  pairs.compute(&model, config->model_params(), select, config, 0);
  EXPECT_NEAR(1., visit.energy()/pairs.energy(), 1e-12);
  visit.VisitModel::compute(&model, config->model_params(), config, 0);
  pairs.VisitModel::compute(&model, config->model_params(), config, 0);
  EXPECT_NEAR(1., visit.energy()/pairs.energy(), 1e-12);
  EXPECT_LT(std::abs(visit.energy()), 1e6);
  *sum += std::abs(visit.energy());
}

TEST(VisitAllSites, compare_with_pairs) {
  for (argtype args : std::vector<argtype>({
      {{"side_length", "9,10,11"}},
      {{"side_length", "9,10,11"}, {"periodic", "true,false,true"}},
      {{"side_length", "9,10,11"}, {"xy", "1"}, {"xz", "-1.5"}, {"yz", "0.5"}}
      })) {
    args.insert({"particle_type", "lj:../particle/lj.txt,"
      "spce:../particle/spce.txt,trimer:../particle/trimer_0.4L.txt"});
    args.insert({"add_num_lj_particles", "60"});
    args.insert({"add_num_spce_particles", "20"});
    args.insert({"add_num_trimer_particles", "60"});
    args.insert({"cutoff", "3"});
    Configuration config(args);
    // sites with different cutoffs
    config.set_model_param("cutoff", 0, 0, 4.);
    config.set_model_param("cutoff", 0, 3, 1.5);
    RandomMT19937 random(argtype({{"seed", "123"}}));
    Position disp;
    for (int part = 0; part < config.num_particles(); ++part) {
      // jitter on a lattice to avoid overlaps, which would hide other errors.
      random.position_in_cube(3, 0.3, &disp);
      disp.add(Position({1.5*(part % 6) - 4., 1.66*((part/6) % 6) - 4.5,
                         2.75*(part/36) - 5.}));
      config.displace_particle(Select(part, config.select_particle(part)), disp);
    }
    // ghosts, one of which is added again at the end of the selection
    for (const int part : {3, 7, 70, 100}) {
      config.remove_particle(Select(part, config.select_particle(part)));
    }
    config.add_particle_of_type(0);
    EXPECT_FALSE(config.selection_of_all().is_sorted());
    Select unphysical;
    unphysical.add_site(101, 1);
    config.set_selection_physical(unphysical, false);

    double sum = 0.;
    // includes a ghost (7), and the particle with an unphysical site (101)
    for (const int part : {0, 3, 7, 65, 99, 101, 139}) {
      const Select all(part, config.select_particle(part));
      compare_with_pairs<VisitModel>(all, &config, &sum);
      compare_with_pairs<VisitModelCutoffOuter>(all, &config, &sum);
      if (config.select_particle(part).num_sites() == 3) {
        Select some;
        some.add_sites(part, {1, 2});
        if (part >= 80) compare_with_pairs<VisitModel>(some, &config, &sum);
      }
    }
    EXPECT_GT(sum, 1.);
    config.check();
  }
}

}  // namespace feasst
