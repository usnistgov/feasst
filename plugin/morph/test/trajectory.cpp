#include "monte_carlo/test/trajectory.h"

namespace feasst {

TEST(Trajectory, morph_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"},
      {"particle_type", "../particle/lj.txt,../particle/lj.txt"},
      {"distinct_site_types", "1"}, {"epsilonLJ@1", "1.5"},
      {"sigmaLJ@1", "0.9"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}}},
    {"ThermoParams", {{"beta", "0.7"}, {"chemical_potential", "-5,-5"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialTransfer", {{"particle_type", "0"}}},
    {"TrialTransfer", {{"particle_type", "1"}}},
    {"TrialMorph", {{"particle_type", "0"}, {"particle_type_morph", "1"}}},
    {"TrialMorph", {{"particle_type", "1"}, {"particle_type_morph", "0"}}},
  }}, true);
  test_trajectory("morph_muVT", mc.get(), 2000, {-21.5877716681957});
}

}  // namespace feasst
