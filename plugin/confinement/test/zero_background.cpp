#include <cmath>
#include "utils/test/utils.h"
#include "math/include/random_mt19937.h"
#include "math/include/position.h"
#include "configuration/include/select.h"
#include "configuration/include/configuration.h"
#include "system/include/lennard_jones.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "system/include/visit_model_cell.h"
#include "system/include/potential_factory.h"
#include "system/include/system.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/trial_translate.h"
#include "steppers/include/check_energy.h"
#include "confinement/include/zero_background.h"

namespace feasst {

TEST(ZeroBackground, serialize) {
  auto obj = MakeZeroBackground();
  ZeroBackground obj2 = test_serialize(*obj);
}

// With and without optimized potentials, the energy is zero after
// ZeroBackground, and CheckEnergy compares the same potentials.
TEST(ZeroBackground, optimized) {
  for (const bool optimized : {false, true}) {
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "123"}}));
    auto config = MakeConfiguration({{"cubic_side_length", "13"},
      {"particle_type", "lj:../particle/lj_new.txt"},
      {"add_num_lj_particles", "30"}});
    // place the particles on a lattice, so that they do not overlap.
    for (int part = 0; part < config->num_particles(); ++part) {
      Select select;
      select.add_particle(config->particle(part), part);
      config->displace_particle(select, Position({
        -5. + 3.*(part % 4), -5. + 3.*((part/4) % 4), -5. + 3.*(part/16)}));
    }
    mc.add(config);
    mc.add(MakePotential(MakeLennardJones()));
    if (optimized) {
      mc.add_to_optimized(MakePotential(MakeLennardJones(),
                                        MakeVisitModelCell()));
    }
    mc.run(MakeZeroBackground());
    EXPECT_EQ(2, mc.system().unoptimized().num());
    EXPECT_EQ(optimized ? 2 : 0, mc.system().optimized().num());
    mc.set(MakeThermoParams({{"beta", "1.2"}}));
    mc.set(MakeMetropolis());
    EXPECT_NEAR(0., mc.criteria().current_energy(), 1e-8);
    mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "0.5"}}));
    mc.add(MakeCheckEnergy({{"trials_per_update", "100"},
                            {"tolerance", "1e-8"}}));
    mc.attempt(2e3);
  }
}

}  // namespace feasst
