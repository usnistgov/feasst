#include "utils/test/utils.h"
#include <fstream>
#include "monte_carlo/test/monte_carlo_utils.h"
#include "math/include/accumulator.h"
#include "math/include/constants.h"
#include "configuration/include/configuration.h"
#include "system/include/lennard_jones.h"
#include "system/include/long_range_corrections.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "steppers/include/mean_squared_displacement.h"
#include "steppers/include/tune.h"
#include "steppers/include/check_energy.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/trial_add.h"
#include "monte_carlo/include/trial_translate.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"

namespace feasst {

TEST(MeanSquaredDisplacement, msd) {
  MonteCarlo mc;
  mc.add(MakeConfiguration({{"cubic_side_length", "8"},
                            {"particle_type", "../particle/lj_new.txt"}}));
  mc.add(MakePotential(MakeLennardJones()));
  mc.add(MakePotential(MakeLongRangeCorrections()));
  mc.set(MakeThermoParams({{"beta", "1.2"}, {"chemical_potential", "1."}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "1."}}));
  mc.add(MakeTrialAdd({{"particle_type", "0"}}));
  mc.run(MakeRun({{"until_num_particles", "50"}}));
  mc.run(MakeRemove({{"name", "TrialAdd"}}));
//  mc.add(MakeLogAndMovie({{"trials_per_write", str(1e4)}, {"output_file", "tmp/lj"}}));
  mc.add(MakeCheckEnergy({{"trials_per_update", str(1e4)}, {"tolerance", str(1e-9)}}));
  mc.add(MakeTune());
  mc.add(MakeMeanSquaredDisplacement({
    {"trials_per_update", "10"},
    {"trials_per_write", "100"},
    {"updates_per_origin", "10"},
    {"output_file", "tmp/msd.txt"},
  }));
  mc.attempt(1e3);
  auto mc2 = test_serialize_unique(mc);
}

// The index of a particle in a group is not the same as in the Configuration.
TEST(MeanSquaredDisplacement, group) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "20"},
      {"particle_type", "lj:../particle/lj_new.txt,trimer:../particle/trimer.txt"},
      {"add_num_lj_particles", "3"}, {"add_num_trimer_particles", "2"},
      {"group", "tail"}, {"tail_site_type", "R"}}},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1,1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"particle_type", "trimer"}, {"tunable_param", "1"}}},
    {"MeanSquaredDisplacement", {{"group_index", "1"},
      {"trials_per_update", "1"}, {"trials_per_write", "10"},
      {"output_file", "tmp/msd_group.txt"}}},
    {"Run", {{"num_trials", "10"}}},
  }}, true);
  std::ifstream file("tmp/msd_group.txt");
  int frame, num;
  double msd;
  file >> frame >> msd >> num;
  EXPECT_EQ(0, frame);
  EXPECT_NEAR(0., msd, NEAR_ZERO);
  EXPECT_EQ(4, num);  // two R sites in each of the two trimers
  file >> frame >> msd >> num;
  EXPECT_EQ(1, frame);
  EXPECT_GT(msd, 0.);
  EXPECT_LT(msd, 3.);
}

}  // namespace feasst
