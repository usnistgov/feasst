#include "monte_carlo/test/trajectory.h"

namespace feasst {

// The only trajectory with Euler angles.
TEST(Trajectory, aniso_table_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"},
      {"particle_type", "../plugin/aniso/particle/aniso_tabular.txt"}}},
    {"Potential", {{"Model", "TwoBodyTable"},
      {"VisitModelInner", "VisitModelInnerTable"},
      {"table_file", "../plugin/aniso/test/data/dat_sqw_3rel_2z.txt"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "-3.6"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialRotate", {{"tunable_param", "40"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("aniso_table_muVT", mc.get(), 2000, {-7.99998893663323}, false);
  Euler euler;
  mc->configuration().site_euler(0, 0, &euler);
  EXPECT_NE(0., euler.theta());
}

}  // namespace feasst
