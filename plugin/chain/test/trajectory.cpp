#include "monte_carlo/test/trajectory.h"

namespace feasst {

// The partial regrowths make the sites that are not yet grown unphysical.
TEST(Trajectory, octane) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "30"},
      {"particle_type", "../particle/n-octane.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"Potential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelIntra"}, {"intra_cut", "3"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "0.002"}, {"chemical_potential", "10"}}},
    {"Metropolis", {{}}},
    {"TrialAdd", {{"particle_type", "0"}}},
    {"Run", {{"until_num_particles", "6"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"TrialTranslate", {{"tunable_param", "2"}}},
    {"TrialParticlePivot", {{"particle_type", "0"}, {"tunable_param", "40"}}},
    {"TrialGrowFile", {{"grow_file",
      "../plugin/chain/test/data/trappe_grow_canonical.txt"}}},
  }}, true);
  test_trajectory("octane", mc.get(), 2000, {1982.55058591383});
}

TEST(Trajectory, chain) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "14"},
      {"particle_type", "../plugin/chain/particle/chain5.txt"},
      {"add_num_0_particles", "1"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"Potential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelIntra"}, {"intra_cut", "1"}}},
    {"ThermoParams", {{"beta", "0.5"}, {"chemical_potential", "10"}}},
    {"Metropolis", {{}}},
    {"TrialAdd", {{"particle_type", "0"}}},
    {"Run", {{"until_num_particles", "10"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialPivot", {{"particle_type", "0"}, {"tunable_param", "40"}}},
    {"TrialCrankshaft", {{"particle_type", "0"}, {"tunable_param", "40"}}},
  }}, true);
  test_trajectory("chain", mc.get(), 2000, {-15.0612260212765});
}

}  // namespace feasst
