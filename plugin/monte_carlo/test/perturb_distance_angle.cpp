#include "utils/test/utils.h"
#include "monte_carlo/include/trial_select_angle.h"
#include "system/include/system.h"
#include "configuration/include/site.h"
#include "configuration/include/particle.h"
#include "configuration/include/configuration.h"
#include "math/include/random_mt19937.h"
#include "math/include/constants.h"
#include "monte_carlo/include/perturb_distance_angle.h"

namespace feasst {

TEST(PerturbDistanceAngle, serialize) {
  PerturbDistanceAngle add;
  PerturbDistanceAngle add2 = test_serialize(add);
}

TEST(PerturbDistanceAngle, initially_collinear) {
  System system;
  system.add(MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "p:../plugin/monte_carlo/test/data/linear_trimer.txt"},
    {"add_num_p_particles", "1"}}));
  TrialSelectAngle select({{"particle_type", "p"}, {"mobile_site", "A2"},
    {"anchor_site", "A1"}, {"anchor_site2", "A0"}});
  select.precompute(&system);
  PerturbDistanceAngle perturb;
  perturb.precompute(&select, &system);
  RandomMT19937 random(argtype({{"seed", "123"}}));
  ASSERT_TRUE(select.sel(&system, &random));
  perturb.place_in_circle(1., 2.*PI/3., &system, &select, &random);
  const Particle& part = system.configuration().particle(0);
  EXPECT_NEAR(2.*PI/3., part.site(1).position().vertex_angle_radians(
    part.site(0).position(), part.site(2).position()), 1e-10);
}

}  // namespace feasst
