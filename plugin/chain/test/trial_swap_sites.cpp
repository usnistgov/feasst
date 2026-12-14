#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "configuration/include/select.h"
#include "system/include/lennard_jones.h"
#include "system/include/system.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/trial_select.h"
#include "monte_carlo/include/metropolis.h"
#include "chain/include/trial_swap_sites.h"

namespace feasst {

TEST(TrialSwapSites, swap) {
  // The second argtype is the deprecated form.
  for (const argtype& args : std::vector<argtype>({
      {{"particle_type", "chain"}, {"site_type0", "0"}, {"site_type1", "1"}},
      {{"particle_type", "chain"}, {"site_type1", "0"}, {"site_type2", "1"}}})) {
    System sys;
    sys.add(MakeConfiguration({{"cubic_side_length", "20"},
      {"particle_type", "chain:../particle/chain10_3types.txt"},
      {"add_num_chain_particles", "1"}}));
    sys.add(MakePotential(MakeLennardJones()));
    sys.energy();
    sys.set(MakeThermoParams({{"beta", "1.0"}}));
    auto random = MakeRandomMT19937();
    auto criteria = MakeMetropolis();
    criteria->set_current_energy(sys.energy());
    criteria->set_current_energy_profile({0.});
    auto trial = MakeTrialSwapSites(args);
    trial->attempt(criteria.get(), &sys, random.get());
    EXPECT_EQ(trial->num_success(), 1);
    EXPECT_EQ(sys.configuration().site_type(0, 0), 0);
    const int site_index = trial->stage(0).trial_select().mobile().site_index(0, 0);
    EXPECT_TRUE(site_index == 1 ||
                site_index == 3 ||
                site_index == 4 ||
                site_index == 5 ||
                site_index == 6 ||
                site_index == 7 ||
                site_index == 8 ||
                site_index == 9);
    EXPECT_EQ(sys.configuration().site_type(0, site_index), 1);
  }
}

}  // namespace feasst
