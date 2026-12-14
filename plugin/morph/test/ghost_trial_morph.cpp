#include <cmath>
#include "utils/test/utils.h"
#include "math/include/accumulator.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "system/include/lennard_jones.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_translate.h"
#include "steppers/include/check_energy.h"
#include "morph/include/ghost_trial_morph.h"

namespace feasst {

TEST(GhostTrialMorph, serialize) {
  GhostTrialMorph reject;
  auto reject2 = test_serialize_unique(reject);
  GhostTrialMorph morph({{"particle_type", "0"}, {"particle_type_morph", "1"}});
  auto morph2 = test_serialize_unique(morph);
}

// Two LJ particles at the potential minimum (U=-1).
// With epsilonLJ@1=4, morphing either particle yields U=-sqrt(1*4)=-2.
TEST(GhostTrialMorph, analytical) {
  MonteCarlo mc;
  mc.add(MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "../particle/lj.txt,../particle/lj.txt"},
    {"distinct_site_types", "1"}, {"epsilonLJ@1", "4"},
    {"add_num_0_particles", "2"}}));
  Configuration * config = mc.get_system()->get_configuration();
  Position disp({std::pow(2., 1./6.), 0., 0.});
  config->displace_particle(Select(1, config->particles()), disp);
  mc.add(MakePotential(MakeLennardJones()));
  const double beta = 0.7, mu0 = -1.2, mu1 = -0.9;
  mc.set(MakeThermoParams({{"beta", str(beta)},
    {"chemical_potential", str(mu0) + "," + str(mu1)}}));
  mc.set(MakeMetropolis());
  EXPECT_NEAR(mc.criteria().current_energy(), -1, 1e-12);

  GhostTrialMorph forward({{"particle_type", "0"}, {"particle_type_morph", "1"}});
  GhostTrialMorph reverse({{"particle_type", "1"}, {"particle_type_morph", "0"}});
  forward.initialize(&mc);
  reverse.initialize(&mc);
  for (int i = 0; i < 10; ++i) {
    forward.update(&mc);
    reverse.update(&mc);
  }
  // N_0/(N_1 + 1)*exp(-beta*(dU - mu1 + mu0))
  EXPECT_EQ(forward.metropolis_prob().num_values(), 10);
  EXPECT_NEAR(forward.metropolis_prob().average(),
              2.*std::exp(-beta*(-1. - mu1 + mu0)), 1e-10);
  // there are no particles of type 1 to morph.
  EXPECT_EQ(reverse.metropolis_prob().num_values(), 10);
  EXPECT_EQ(reverse.metropolis_prob().average(), 0.);

  // the system is unchanged
  EXPECT_EQ(mc.configuration().num_particles_of_type(0), 2);
  EXPECT_EQ(mc.configuration().num_particles_of_type(1), 0);
  EXPECT_NEAR(mc.get_system()->energy(), -1, 1e-12);
}

// Morphing between identical types has an acceptance of N_0/(N_1 + 1) for any
// configuration. CheckEnergy tests that the ghost trials do not alter the system.
TEST(GhostTrialMorph, monte_carlo) {
  MonteCarlo mc;
  mc.add(MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "../particle/lj.txt,../particle/lj.txt"},
    {"add_num_0_particles", "3"},
    {"add_num_1_particles", "1"}}));
  Configuration * config = mc.get_system()->get_configuration();
  for (int part = 1; part < 4; ++part) {
    Position disp({1.2*part, 0., 0.});
    config->displace_particle(Select(part, config->particles()), disp);
  }
  mc.add(MakePotential(MakeLennardJones()));
  mc.set(MakeThermoParams({{"beta", "1"}, {"chemical_potential", "1,1"}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"tunable_param", "1"}}));
  mc.add(std::make_shared<GhostTrialMorph>(argtype({
    {"particle_type", "0"}, {"particle_type_morph", "1"},
    {"trials_per_update", "2"}, {"trials_per_write", "100"},
    {"output_file", "tmp/ghost_morph.csv"}})));
  mc.add(MakeCheckEnergy({{"trials_per_update", "1"}, {"tolerance", "1e-8"}}));
  mc.attempt(1000);

  // continue from a checkpoint
  auto mc2 = test_serialize_unique(mc);
  mc2->attempt(1000);
  auto ghost = dynamic_cast<const GhostTrialMorph*>(&mc2->modify(0));
  ASSERT_NE(ghost, nullptr);
  EXPECT_EQ(ghost->metropolis_prob().num_values(), 1000);
  EXPECT_NEAR(ghost->metropolis_prob().average(), 3./2., 1e-8);
  EXPECT_EQ(mc2->configuration().num_particles_of_type(0), 3);
  EXPECT_EQ(mc2->configuration().num_particles_of_type(1), 1);
}

}  // namespace feasst
