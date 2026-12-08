#include "monte_carlo/test/trajectory.h"

namespace feasst {

void test_mw_trajectory(const std::string& name, const argtype& optimized,
    const double expected_energy) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "20"},
      {"particle_type", "mw:../plugin/many_body/particle/mw.txt"}}},
    {"Potential", {{"Model", "StillingerWeber"}}},
    {"OptPotential", optimized},
    {"ThermoParams", {{"beta", "0.2"}, {"chemical_potential", "-40"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "0.5"}}},
    {"TrialTransfer", {{"particle_type", "mw"}, {"weight", "4"}}},
  }}, true);
  test_trajectory(name, mc.get(), 2000, {expected_energy});
}

TEST(Trajectory, mw_muVT) {
  test_mw_trajectory("mw_muVT", {{"Model", "StillingerWeber"}}, -2926.38007373883);
}

TEST(Trajectory, mw_cell_muVT) {
  test_mw_trajectory("mw_cell_muVT", {{"Model", "StillingerWeber"},
    {"VisitModel", "VisitModelCell"}}, -2926.38007373883);
}

TEST(Trajectory, mw_opt_muVT) {
  test_mw_trajectory("mw_opt_muVT", {{"Model", "StillingerWeber"},
    {"VisitModel", "VisitModelCellOptSW"}}, -2926.38007373883);
}

}  // namespace feasst
