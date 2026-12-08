#include "utils/test/utils.h"
#include <cmath>
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "configuration/include/particle.h"
#include "configuration/include/site.h"
#include "system/include/hard_sphere.h"
#include "system/include/potential.h"
#include "system/include/system.h"
#include "system/include/thermo_params.h"
#include "system/include/visit_model_intra.h"
#include "monte_carlo/include/acceptance.h"
#include "monte_carlo/include/perturb_distance.h"
#include "monte_carlo/include/trial_select_bond.h"

namespace feasst {

// Only the bond energy of the accepted attempt is excluded from Rosenbluth.
TEST(BondHarmonic, perturb_distance_potential_acceptance) {
  System system;
  system.add(MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "p:../plugin/models/test/data/harmonic_dimer.txt"},
    {"add_num_p_particles", "1"}, {"cutoff", "3"}}));
  // reject bonds shorter than the hard sphere diameter, about half of attempts.
  system.add(MakePotential(MakeHardSphere(), MakeVisitModelIntra({{"intra_cut", "0"}})));
  system.set(MakeThermoParams({{"beta", "1"}}));
  system.precompute();
  TrialSelectBond select({{"particle_type", "p"}, {"mobile_site", "A1"},
                          {"anchor_site", "A0"}});
  select.precompute(&system);
  PerturbDistance perturb(argtype({{"potential_acceptance", "0"}}));
  perturb.precompute(&select, &system);
  RandomMT19937 random(argtype({{"seed", "123"}}));
  Acceptance acceptance;
  for (int i = 0; i < 20; ++i) {
    ASSERT_TRUE(select.sel(&system, &random));
    select.zero_exclude_energy();
    perturb.move(false, &system, &select, &random, &acceptance);
    const Particle& part = system.configuration().particle(0);
    const double distance =
      part.site(0).position().distance(part.site(1).position());
    EXPECT_GE(distance, 1.);
    EXPECT_NEAR(5.*std::pow(distance - 1., 2), select.exclude_energy(), 1e-10);
  }
}

}  // namespace feasst
