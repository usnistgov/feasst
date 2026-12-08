#include "monte_carlo/test/trajectory.h"

namespace feasst {

TEST(Trajectory, flat_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"},
      {"particle_type", "../particle/lj.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"OptPotential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelFlat"}}},
    {"ThermoParams", {{"beta", "0.7"}, {"chemical_potential", "-4"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("flat_muVT", mc.get(), 2000, {-29.1792237729621});
}

}  // namespace feasst
