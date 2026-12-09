#include <cmath>
#include <string>
#include <utility>
#include "utils/test/utils.h"
#include "math/include/constants.h"
#include "math/include/position.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "system/include/system.h"
#include "monte_carlo/include/trial_select_particle.h"
#include "cluster/include/perturb_point_reflect.h"

namespace feasst {

TEST(PerturbPointReflect, serialize) {
  PerturbPointReflect reflect;
  auto reflect2 = test_serialize(reflect);
}

double dihedral_radians(const System& system) {
  const Configuration& config = system.configuration();
  return config.site_position(0, 0).torsion_angle_radians(
    config.site_position(0, 1), config.site_position(0, 2),
    config.site_position(0, 3));
}

// Return the dihedral angle before and after the reflection.
std::pair<double, double> reflect_dihedral(const std::string& particle_type) {
  System system;
  system.add(MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", particle_type}, {"add_num_0_particles", "1"}}));
  TrialSelectParticle select(argtype({{"particle_type", "0"}}));
  select.precompute(&system);
  select.select_particle(0, system.configuration());
  const double before = dihedral_radians(system);
  PerturbPointReflect().move(Position({1, 2, 3}), &system, &select);
  return {before, dihedral_radians(system)};
}

TEST(PerturbPointReflect, dihedral) {
  // The sign changes, which is allowed because TraPPE is symmetric.
  const auto butane = reflect_dihedral("../particle/n-butane.txt");
  EXPECT_NEAR(PI/2., std::abs(butane.first), 1e-8);
  EXPECT_NEAR(-butane.first, butane.second, 1e-8);
  TRY(
    reflect_dihedral("../plugin/chain/test/data/tetramer_signed_harmonic.txt");
    CATCH_PHRASE("depends on the sign");
  );
}

}  // namespace feasst
