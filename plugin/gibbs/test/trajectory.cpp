#include "monte_carlo/test/trajectory.h"

namespace feasst {

TEST(Trajectory, gibbs) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"xyz_file",
        "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"},
      {"name", "0"}, {"particle_type", "lj:../particle/lj_new.txt"},
      {"cutoff", "2"}}},
    {"Configuration", {{"cubic_side_length", "10"}, {"name", "1"},
      {"particle_type", "lj:../particle/lj_new.txt"}, {"cutoff", "2"},
      {"add_num_lj_particles", "1"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "0"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "1"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "0"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "1"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "0"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "1"}}},
    {"ThermoParams", {{"beta", "0.9"}, {"chemical_potential", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"config", "0"}}},
    {"TrialTranslate", {{"config", "1"}}},
    {"TrialGibbsParticleTransfer", {{"particle_type", "lj"},
                                    {"reference_index", "0"}}},
    {"TrialGibbsVolumeTransfer", {{"tunable_param", "20"},
                                  {"reference_index", "0"}, {"weight", "0.03"}}},
  }}, true);
  test_trajectory("gibbs", mc.get(), 2000, {-0.686270200010487, -2.30080600196404});
}

}  // namespace feasst
