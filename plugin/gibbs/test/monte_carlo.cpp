#include <memory>
#include <cmath>
#include "utils/test/utils.h"
#include "utils/include/io.h"
#include "utils/include/checkpoint.h"
#include "utils/include/progress_report.h"
#include "math/include/accumulator.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "system/include/potential.h"
#include "system/include/lennard_jones.h"
#include "system/include/long_range_corrections.h"
#include "system/include/visit_model_intra.h"
#include "system/include/visit_model_cell.h"
#include "system/include/dont_visit_model.h"
#include "system/include/ideal_gas.h"
#include "system/include/system.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "monte_carlo/include/trial.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/constrain_num_particles.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_volume.h"
#include "monte_carlo/include/trial_add.h"
#include "monte_carlo/include/trial_translate.h"
#include "actions/include/run.h"
#include "steppers/include/num_particles.h"
#include "steppers/include/movie.h"
#include "steppers/include/tune.h"
#include "steppers/include/check_energy.h"
#include "steppers/include/log.h"
#include "steppers/include/movie.h"
#include "gibbs/include/trial_gibbs_particle_transfer.h"
#include "gibbs/include/trial_gibbs_volume_transfer.h"

namespace feasst {

TEST(MonteCarlo, gibbs_ensemble) {
  auto trial = MakeTrialGibbsParticleTransfer();
  auto mc = MakeMonteCarlo({{
    //{"RandomMT19937", {{"seed", "12345"}}},
    {"Configuration", {{"name", "first"}, {"xyz_file", "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"},
      {"particle_type", "0:../particle/lj.txt"}, {"group0", "first"}, {"first_particle_index", "0"}, {"cutoff", "2"}}},
    {"Configuration", {{"name", "second"}, {"xyz_file", "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"},
      {"particle_type", "0:../particle/lj.txt"}, {"group0", "first"}, {"first_particle_index", "0"}, {"cutoff", "2"}}},
//    {"CopyFollowingLines", {{"for_num_configurations", "2"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "first"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "first"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "first"}, {"ref", "first"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "second"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "second"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "second"}, {"ref", "first"}}},
//    {"EndCopy", {{}}},
    {"ThermoParams", {{"beta", str(1/0.8)}, {"chemical_potential", "1."}, {"pressure", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"config", "first"}}},
    {"TrialTranslate", {{"config", "second"}}},
    {"TrialGrowFile", {{"grow_file", "../plugin/gibbs/test/data/grow.txt"}}},
    {"TrialGibbsParticleTransfer", {{"particle_type", "0"}, {"ref", "first"}, {"configs", "first,second"}}},
    {"TrialGibbsVolumeTransfer", {{"tunable_param", "0.1"}, {"ref", "first"}, {"configs", "first,second"}}},
    {"Tune", {{"trials_per_tune", "4"}}},
    {"Log", {{"trials_per_write", "1e0"}, {"output_file", "tmp/lj.txt"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/lj0.xyz"}, {"config", "first"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/lj1.xyz"}, {"config", "second"}}},
    {"CheckEnergy", {{"trials_per_update", "1e0"}, {"tolerance", str(1e-9)}}},
    {"CheckConstantVolume", {{"trials_per_update", "1e0"}}},
    {"GhostTrialVolume", {{"trials_per_update", str(1e0)}, {"trials_per_write", "1"}, {"output_file", "tmp/lj_p.csv"}}},
    //{"Run", {{"num_trials", "1e2"}}},
    //{"Run", {{"num_trials", "1e6"}}},
  }}, true);
  //}});
  auto mc2 = test_serialize_unique(*mc);
  mc2->run_num_trials(1e2);
  EXPECT_EQ(2, mc2->system().num_configurations());
  EXPECT_NE(mc2->system().potential(0, 0).stored_energy(),
            mc2->system().potential(0, 1).stored_energy());
  EXPECT_EQ(mc2->system().configuration(0).num_particles() +
            mc2->system().configuration(1).num_particles(), 60);
  EXPECT_NEAR(mc2->system().configuration(0).domain().volume() +
              mc2->system().configuration(1).domain().volume(),
              2*std::pow(8,3),
              1e-8);
}

TEST(MonteCarlo, gibbs_adjust) {
  auto mc = MakeMonteCarlo({{
    {"Configuration", {{"name", "0"}, {"xyz_file", "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"},
      {"particle_type", "lj:../particle/lj_new.txt"}, {"cutoff", "2"}}},
    {"Configuration", {{"name", "1"}, {"cubic_side_length", "20"}, {"particle_type", "lj:../particle/lj_new.txt"}, {"add_num_lj_particles", "1"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "0"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "1"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "0"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "1"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "0"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "1"}}},
    {"ThermoParams", {{"beta", str(1/0.8)}, {"chemical_potential", "1."}, {"pressure", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"config", "0"}}},
    {"TrialTranslate", {{"config", "1"}}},
    {"TrialGrowFile", {{"grow_file", "../plugin/gibbs/test/data/grow2.txt"}}},
    {"TrialGibbsParticleTransfer", {{"particle_type", "lj"}, {"reference_index", "0"}}},
    {"TrialGibbsVolumeTransfer", {{"tunable_param", "0.1"}, {"reference_index", "0"}}},
    {"Tune", {{"trials_per_tune", "4"}}},
    {"Log", {{"trials_per_write", "1e0"}, {"output_file", "tmp/lj.txt"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc0.xyz"}, {"config", "0"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc1.xyz"}, {"config", "1"}}},
    {"Density", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc0dens.xyz"}, {"config", "0"}}},
    {"Density", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc1dens.xyz"}, {"config", "1"}}},
    {"CheckEnergy", {{"trials_per_update", "1e0"}, {"tolerance", str(1e-9)}}},
    {"GibbsInitialize", {{"trials_per_update", "1e0"}}},
    {"Run", {{"num_trials", "1e2"}}},
  //}});
  }}, true);
  auto mc2 = test_serialize_unique(*mc);
  EXPECT_EQ(2, mc2->system().num_configurations());
}

TEST(MonteCarlo, gibbs_morph_binary) {
  auto mc = MakeMonteCarlo({{
    //{"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"name", "0"}, {"xyz_file", "../plugin/configuration/test/data/lj.xyz"},
      {"particle_type", "lj:../particle/lj_new.txt,atom:../particle/atom_new.txt"}, {"cutoff", "2"}}},
    {"Configuration", {{"name", "1"}, {"xyz_file", "../plugin/configuration/test/data/atom.xyz"},
      {"particle_type", "lj:../particle/lj_new.txt,atom:../particle/atom_new.txt"}, {"cutoff", "2"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "0"}}},
    {"Potential", {{"Model", "LennardJones"}, {"config", "1"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "0"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}, {"config", "1"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "0"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"config", "1"}}},
    {"ThermoParams", {{"beta", str(1/0.8)}, {"chemical_potential", "1."}, {"pressure", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"config", "0"}}},
    {"TrialTranslate", {{"config", "1"}}},
    {"TrialPositionSwap", {{"particle_type", "lj"}, {"particle_type_morph", "atom"}, {"config", "0"}, {"reference_index", "0"}}},
    {"TrialPositionSwap", {{"particle_type", "lj"}, {"particle_type_morph", "atom"}, {"config", "1"}, {"reference_index", "0"}}},
    //{"TrialGrowFile", {{"grow_file", "../plugin/gibbs/test/data/grow2.txt"}}},
    //{"TrialGibbsParticleTransfer", {{"particle_type", "lj"}, {"reference_index", "0"}}},
    //{"TrialGibbsParticleTransfer", {{"particle_type", "atom"}, {"reference_index", "0"}}},
    {"TrialGibbsMorph", {{"particle_type", "lj"}, {"particle_type_morph", "atom"}, {"reference_index", "0"}}},
    {"TrialGibbsVolumeTransfer", {{"tunable_param", "0.1"}, {"reference_index", "0"}}},
    {"Tune", {{"trials_per_tune", "4"}}},
    {"Log", {{"trials_per_write", "1e0"}, {"output_file", "tmp/lj.txt"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc0.xyz"}, {"config", "0"}}},
    {"Movie", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc1.xyz"}, {"config", "1"}}},
    {"Density", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc0dens.xyz"}, {"config", "0"}}},
    {"Density", {{"trials_per_write", "1e0"}, {"output_file", "tmp/ljc1dens.xyz"}, {"config", "1"}}},
    {"CheckEnergy", {{"trials_per_update", "1e0"}, {"tolerance", str(1e-9)}}},
    {"GibbsInitialize", {{"trials_per_update", "1e0"}}},
    {"Run", {{"num_trials", "1e2"}}},
  //}});
  }}, true);
  auto mc2 = test_serialize_unique(*mc);
  EXPECT_EQ(2, mc2->system().num_configurations());
}

// If the reference is the full potential, then the acceptance of each trial,
// and thus the entire simulation, should be the same as without a reference.
TEST(MonteCarlo, gibbs_morph_reference_is_full_potential) {
  std::vector<double> energy;
  std::vector<int> num;
  for (const bool use_ref : {false, true}) {
    argtype morph = {{"configs", "c0,c1"}, {"particle_type", "lj"},
                     {"particle_type_morph", "atom"}};
    if (use_ref) morph.insert({"ref", "full"});
    auto mc = MakeMonteCarlo({{
      {"RandomMT19937", {{"seed", "123"}}},
      {"Configuration", {{"name", "c0"}, {"cubic_side_length", "5"},
        {"particle_type", "lj:../particle/lj_new.txt,atom:../particle/atom_new.txt"},
        {"cutoff", "2"}, {"epsilonA", "3"}}},
      {"Configuration", {{"name", "c1"}, {"cubic_side_length", "7"},
        {"particle_type", "lj:../particle/lj_new.txt,atom:../particle/atom_new.txt"},
        {"cutoff", "2"}, {"epsilonA", "3"}}},
      {"Potential", {{"config", "c0"}, {"Model", "LennardJones"}}},
      {"Potential", {{"config", "c1"}, {"Model", "LennardJones"}}},
      {"RefPotential", {{"ref", "full"}, {"config", "c0"}, {"Model", "LennardJones"}}},
      {"RefPotential", {{"ref", "full"}, {"config", "c1"}, {"Model", "LennardJones"}}},
      {"ThermoParams", {{"beta", "0.8"}, {"chemical_potential", "1,1"}}},
      {"Metropolis", {{}}},
      {"TrialTranslate", {{"config", "c0"}, {"tunable_param", "0.3"}}},
      {"TrialTranslate", {{"config", "c1"}, {"tunable_param", "0.3"}}},
      {"Run", {{"until_num_particles", "15"}, {"particle_type", "lj"},
        {"config", "c0"}, {"Trial", "TrialAdd"}}},
      {"Run", {{"until_num_particles", "15"}, {"particle_type", "atom"},
        {"config", "c1"}, {"Trial", "TrialAdd"}}},
      {"TrialGibbsMorph", morph},
      {"CheckEnergy", {{"trials_per_update", "100"}, {"tolerance", "1e-8"}}},
      {"Run", {{"num_trials", "2e3"}}},
    }}, true);
    // Morphs occur because each configuration began with only one type.
    const Configuration& config = mc->configuration(0);
    EXPECT_EQ(15, config.num_particles());
    EXPECT_GT(config.num_particles_of_type(1), 0);
    num.push_back(config.num_particles_of_type(1));
    energy.push_back(mc->criteria().current_energy(0));
    energy.push_back(mc->criteria().current_energy(1));
  }
  EXPECT_EQ(num[0], num[1]);
  EXPECT_NEAR(energy[0], energy[2], 1e-8);
  EXPECT_NEAR(energy[1], energy[3], 1e-8);
}

}  // namespace feasst
