#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "utils/include/progress_report.h"
#include "math/include/random_mt19937.h"
#include "math/include/constants.h"
#include "math/include/accumulator.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_inner.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "system/include/lennard_jones.h"
#include "system/include/system.h"
#include "models/include/square_well.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/select.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/trial_add.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/constrain_num_particles.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/acceptance.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"
#include "steppers/include/log.h"
#include "steppers/include/movie.h"
#include "steppers/include/tune.h"
#include "steppers/include/num_particles.h"
#include "steppers/include/energy.h"
#include "steppers/include/check_energy.h"
#include "steppers/include/tune.h"
#include "cluster/include/energy_map_neighbor.h"
#include "cluster/include/trial_avb2.h"
#include "cluster/include/trial_avb4.h"
#include "cluster/include/select_cluster.h"
#include "cluster/include/trial_rigid_cluster.h"
#include "cluster/include/trial_transfer_avb.h"
//#include "cluster/include/trial_add_avb.h"
//#include "cluster/include/trial_remove_avb.h"

namespace feasst {

// Without single particle translations, rigid cluster moves should reject
// cluster coalescence and breakup to satisfy detailed balance.
TEST(MonteCarlo, cluster) {
  for (const bool single_particle_translate : {true, false}) {
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "123"}}));
    mc.add(MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "../particle/lj.txt"},
      {"add_num_0_particles", "3"}}));
    mc.get_system()->get_configuration()->update_positions(
      {{0, 0, 0}, {1.2, 0, 0}, {4, 0, 0}});
    mc.add(MakePotential({{"Model", "LennardJones"},
                          {"EnergyMap", "EnergyMapNeighbor"}}));
    mc.set(MakeThermoParams({{"beta", "4"}, {"chemical_potential", "1."}}));
    mc.set(MakeMetropolis());
    if (single_particle_translate) mc.add(MakeTrialTranslate());
    mc.add(MakeNeighborCriteria({{"energy_maximum", "-0.5"}}));
    auto scluster = MakeSelectCluster({{"neighbor_index", "0"}});
    mc.add(MakeTrialRigidCluster({{"particle_type", "0"},
      {"neighbor_index", "0"}, {"rotate_param", "50"},
      {"translate_param", "1"}}));
    mc.add(MakeCheckEnergy({{"trials_per_update", "10"},
                            {"decimal_places", "8"}}));
    auto num_clusters = [&scluster](const MonteCarlo& mc) {
      return static_cast<int>(scluster->select_clusters(mc.system()).size()); };
    EXPECT_EQ(2, num_clusters(mc));
    auto attempt = [&](MonteCarlo * mc) {
      int min = 3, max = 0;
      for (int trial = 0; trial < 500; ++trial) {
        mc->attempt(1);
        const int num = num_clusters(*mc);
        min = std::min(min, num);
        max = std::max(max, num);
        ASSERT(std::abs(mc->criteria().current_energy() - mc->system()
          .potential(0).visit_model().inner().energy_map().total_energy())
          < 1e-8, "energy of map is not the same.");
      }
      if (single_particle_translate) {
        EXPECT_LT(min, max);
      } else {
        EXPECT_EQ(2, min);
        EXPECT_EQ(2, max);
      }
    };
    attempt(&mc);
    attempt(test_serialize_unique(mc).get());
  }
}

TEST(MonteCarlo, GCMCmap) {
  MonteCarlo mc;
  mc.set(MakeRandomMT19937({{"seed", "123"}}));
  mc.add(MakeConfiguration({{"cubic_side_length", "8"}, {"particle_type", "../particle/lj_new.txt"}}));
  mc.add(MakePotential(MakeLennardJones()));
  mc.set(MakeThermoParams({{"beta", "1.2"}, {"chemical_potential", "1."}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "1."}}));
  const std::string trials_per = str(1e4);
//    mc.add(MakeLogAndMovie({{"trials_per_write", trials_per}, {"output_file", "tmp/lj"}}));
  mc.add(MakeCheckEnergy({{"trials_per_update", trials_per}, {"decimal_places", "6"}}));
  mc.add(MakeTune());
  mc.set(0, MakePotential(MakeLennardJones(),
    MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  mc.set(MakeThermoParams({{"beta", "1.2"}, {"chemical_potential", "-4"}}));
  mc.add(MakeTrialTransfer({{"particle_type", "0"}}));
  mc.add(MakeNumParticles({{"trials_per_write", trials_per},
                           {"output_file", "tmp/ljnum.txt"}}));
  for (int i = 0; i < 1e4; ++i) {
    mc.attempt(1);
    const double en = mc.criteria().current_energy();
    const double en_map = mc.system().potential(0).visit_model().inner().energy_map().total_energy();
    if (std::abs(en - en_map) > 1e-8) {
      FATAL(MAX_PRECISION << "not the same: " << en << " " << en_map);
    }
  }
}

std::unique_ptr<MonteCarlo> mc_avb_test(
    const bool avb = true,
    const int min_particles = 1,
    const bool avb2 = false,
    const bool avb4 = false) {
  auto monte_carlo = std::make_unique<MonteCarlo>();
  // monte_carlo->set(MakeRandomMT19937({{"seed", "default"}}));
  monte_carlo->add(MakeConfiguration({{"cubic_side_length", "6"},
                                     {"particle_type", "../particle/lj.txt"}}));
  if (avb) {
    monte_carlo->add(MakePotential({{"Model", "LennardJones"}, {"EnergyMap", "EnergyMapNeighbor"}}));
  } else {
    monte_carlo->add(MakePotential(MakeLennardJones()));
  }
  monte_carlo->set(MakeThermoParams({{"beta", "0.00001"}, {"chemical_potential", "50."}}));
  monte_carlo->set(MakeMetropolis());
  monte_carlo->add(MakeTrialAdd({{"particle_type", "0"}}));
  monte_carlo->run(MakeRun({{"until_num_particles", str(min_particles)}}));
  monte_carlo->run(MakeRemove({{"name", "TrialAdd"}}));
  monte_carlo->set(MakeThermoParams({{"beta", "0.2"}, {"chemical_potential", "-20."}}));
  monte_carlo->set(MakeMetropolis(
    MakeConstrainNumParticles({{"minimum", str(min_particles)}})));
  if (avb) {
    monte_carlo->add(MakeNeighborCriteria({{"maximum_distance", "3"},
                                          {"minimum_distance", "1"}}));
    if (avb2) {
      monte_carlo->add(MakeTrialAVB2({{"neighbor_index", "0"},
                                     {"particle_type", "0"}}));
    } else if (avb4) {
      monte_carlo->add(MakeTrialAVB4({{"neighbor_index", "0"},
                                     {"particle_type", "0"}}));
    } else {
      monte_carlo->add(MakeTrialTransferAVB(
        {{"particle_type", "0"}, {"neighbor_index", "0"}}));
    }
  } else {
    if (avb2 || avb4) {
      monte_carlo->add(MakeTrialTranslate({{"tunable_param", "4"}}));
    } else {
      monte_carlo->add(MakeTrialTransfer({{"particle_type", "0"}}));
    }
  }
  const int trials_per = 1e4;
  monte_carlo->add(MakeMovie({{"trials_per_write", str(trials_per)},
                             {"output_file", "tmp/ljavb.xyz"},
                             {"clear_file", "true"}}));
  monte_carlo->add(MakeLog({{"trials_per_write", str(trials_per)},
                           {"output_file", "tmp/ljavb_log.txt"},
                           {"clear_file", "true"}}));
  monte_carlo->add(MakeCheckEnergy({{"trials_per_update", str(trials_per)},
                                   {"tolerance", str(1e-8)}}));
  monte_carlo->attempt(1e6);
  monte_carlo->add(MakeNumParticles({{"trials_per_write", str(trials_per)},
                                    {"output_file", "tmp/ljavbnum.txt"}}));
  monte_carlo->add(MakeEnergy({{"trials_per_write", str(trials_per)},
                              {"output_file", "tmp/ljavbe.txt"}}));
  monte_carlo->attempt(1e6);
  return test_serialize_unique(*monte_carlo);
}

const double z_factor = 20.;

TEST(MonteCarlo, GCMC_AVB_LONG) {
  auto mc_avb = mc_avb_test(true);
  auto mc_noavb = mc_avb_test(false);
  INFO(mc_avb->analyze(2).accumulator().str())
  INFO(mc_avb->analyze(3).accumulator().str())
  INFO(mc_noavb->analyze(2).accumulator().str())
  INFO(mc_noavb->analyze(3).accumulator().str())
  EXPECT_TRUE(mc_avb->analyze(2).accumulator().is_equivalent(
            mc_noavb->analyze(2).accumulator(), z_factor, 0, true));
//  EXPECT_TRUE(mc_avb->analyze(3).accumulator().is_equivalent(
//            mc_noavb->analyze(3).accumulator(), 3, 0, true));
}

TEST(MonteCarlo, MC_AVB2_AVB4_LONG) {
  const int num_particles = 10;
  auto mc_noavb = mc_avb_test(false, num_particles, true);
  EXPECT_NEAR(10, mc_noavb->analyze(2).accumulator().average(), NEAR_ZERO);
  INFO(mc_noavb->analyze(3).accumulator().str())

  auto mc_avb2 = mc_avb_test(true, num_particles, true);
  INFO(mc_avb2->analyze(3).accumulator().str())
  EXPECT_NEAR(10, mc_avb2->analyze(2).accumulator().average(), NEAR_ZERO);
  EXPECT_TRUE(mc_avb2->analyze(3).accumulator().is_equivalent(
             mc_noavb->analyze(3).accumulator(), z_factor, 0, true));

  if (true) {
    auto mc_avb4 = mc_avb_test(true, num_particles, false, true);
    EXPECT_NEAR(10, mc_avb4->analyze(2).accumulator().average(), NEAR_ZERO);
    INFO(mc_avb4->analyze(3).accumulator().str())
    EXPECT_TRUE(mc_avb4->analyze(3).accumulator().is_equivalent(
               mc_noavb->analyze(3).accumulator(), z_factor, 0, true));
  }
}

// Simulate rigid dimers with an AVB trial, or without AVB if site is empty.
std::unique_ptr<MonteCarlo> dimer_avb_test(const std::string& trial,
    const std::string& site, const std::string& target_site,
    const int num_steps, const int num_trials) {
  auto mc = std::make_unique<MonteCarlo>();
  auto parse = [&mc](const std::string& name, const argtype& args) {
    arglist list = {{name, args}};
    mc->parse_args(&list, true);
  };
  parse("RandomMT19937", {{"seed", "123"}});
  parse("Configuration", {{"cubic_side_length", "6"},
    {"particle_type", "d:../particle/dimer.txt"}});
  parse("NeighborCriteria", {{"maximum_distance", "1.6"},
    {"minimum_distance", "0.8"}, {"site_type0", "D"}, {"site_type1", "D"}});
  parse("Potential", {{"Model", "LennardJones"},
    {"EnergyMap", "EnergyMapNeighbor"}});
  parse("RefPotential", {{"Model", "LennardJones"}, {"ref", "lj"}});
  parse("ThermoParams", {{"beta", "0.35"}, {"chemical_potential", "-9"}});
  parse("Metropolis", {});
  parse("TrialTranslate", {{"tunable_param", "1"}});
  parse("TrialRotate", {{"tunable_param", "40"}});
  parse("TrialAdd", {{"particle_type", "d"}});
  parse("Run", {{"until_num_particles", "8"}});
  parse("Remove", {{"name", "TrialAdd"}});
  argtype args = {{"particle_type", "d"}, {"weight", "6"}};
  if (!site.empty()) {
    args.insert({{"site", site}, {"target_particle_type", "d"},
      {"target_site", target_site}, {"neighbor_index", "0"},
      {"num_steps", str(num_steps)}});
    if (num_steps > 1) args.insert({"ref", "lj"});
  }
  if (!trial.empty()) parse(trial, args);
  parse("CheckEnergy", {{"trials_per_update", str(num_trials/30)},
    {"decimal_places", "6"}});
  mc->attempt(num_trials/10);
  parse("NumParticles", {});
  parse("Energy", {});
  mc->attempt(num_trials);
  const Configuration& config = mc->configuration();
  Position pos0, pos1;
  for (const int part : config.group_select(0).particle_indices()) {
    config.select_site_position(part, 0, &pos0);
    config.select_site_position(part, 1, &pos1);
    pos0.subtract(pos1);
    EXPECT_NEAR(pos0.distance(), 1., 1e-8);
  }
  return mc;
}

// Particles with multiple sites remain rigid, regardless of the AVB site.
TEST(MonteCarlo, avb_dimer) {
  for (const std::string trial : {"TrialAVB2", "TrialAVB4", "TrialTransferAVB"}) {
    for (const std::string site : {"D1", "D2"}) {
      auto mc = dimer_avb_test(trial, site, "D1", 1, 300);
      EXPECT_GT(mc->trials().num_success(), 0);
    }
  }
}

// AVB and cluster trials in the second configuration are the same as if it were
// the only one.
TEST(MonteCarlo, avb_cluster_configs) {
  auto run = [](const std::string& trial, const bool first) {
    auto mc = std::make_unique<MonteCarlo>();
    auto parse = [&mc](const std::string& name, const argtype& args) {
      arglist list = {{name, args}};
      mc->parse_args(&list, true);
    };
    parse("RandomMT19937", {{"seed", "123"}});
    std::vector<std::string> configs = {"b"};
    // the first configuration has a different size and number of particles.
    if (first) {
      configs = {"a", "b"};
      parse("Configuration", {{"name", "a"}, {"cubic_side_length", "20"},
        {"particle_type", "lj:../particle/lj_new.txt"}, {"add_num_lj_particles", "2"}});
    }
    parse("Configuration", {{"name", "b"}, {"cubic_side_length", "8"},
      {"particle_type", "lj:../particle/lj_new.txt"},
      {"xyz_file", "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"}});
    for (const std::string& config : configs) {
      parse("NeighborCriteria", {{"maximum_distance", "1.6"},
        {"minimum_distance", "0.8"}, {"config", config}});
      parse("Potential", {{"Model", "LennardJones"},
        {"EnergyMap", "EnergyMapNeighborCriteria"}, {"neighbor_index", "0"},
        {"config", config}});
    }
    parse("ThermoParams", {{"beta", "1"}, {"chemical_potential", "-3"}});
    parse("Metropolis", {});
    argtype args = {{"particle_type", "lj"}, {"config", "b"}};
    if (trial == "TrialRigidCluster") {
      args.insert({{"translate_param", "1"}, {"rotate_param", "50"}});
    } else {
      args.insert({{"site", "LJ1"}, {"target_particle_type", "lj"},
        {"target_site", "LJ1"}});
    }
    parse(trial, args);
    parse("CalculateCluster", {{"trials_per_update", "20"}, {"config", "b"}});
    parse("CheckEnergy", {{"trials_per_update", "10"}, {"tolerance", "1e-8"}});
    mc->attempt(200);
    return mc;
  };
  for (const std::string trial : {"TrialAVB2", "TrialAVB4",
      "TrialTransferAVB", "TrialRigidCluster"}) {
    auto one = run(trial, false);
    auto two = run(trial, true);
    EXPECT_GT(one->trials().num_success(), 0);
    EXPECT_EQ(one->trials().num_success(), two->trials().num_success());
    const Configuration& config1 = one->system().configuration(0);
    const Configuration& config2 = two->system().configuration(1);
    EXPECT_NEAR(one->criteria().current_energy(0),
                two->criteria().current_energy(1), 1e-8);
    EXPECT_EQ(config1.num_particles(), config2.num_particles());
    EXPECT_EQ(2, two->system().configuration(0).num_particles());
    const Accumulator& size1 = one->modify(0).accumulator();
    const Accumulator& size2 = two->modify(0).accumulator();
    EXPECT_GT(size1.average(), 1);
    EXPECT_NEAR(size1.average(), size2.average(), 1e-12);
    for (int part = 0; part < config1.num_particles(); ++part) {
      for (int dim = 0; dim < 3; ++dim) {
        EXPECT_NEAR(config1.site_coord(part, 0, dim),
                    config2.site_coord(part, 0, dim), 1e-8);
      }
    }
  }
}

TEST(MonteCarlo, neighbor_criteria_config) {
  System system;
  TRY(
    system.add(MakeNeighborCriteria());
    CATCH_PHRASE("Configuration must be added before NeighborCriteria");
  );
  for (const std::string name : {"a", "b"}) {
    system.add(MakeConfiguration({{"name", name}, {"cubic_side_length", "8"},
      {"particle_type", "lj:../particle/lj_new.txt"}}));
  }
  system.add(MakeNeighborCriteria({{"maximum_distance", "1"}}));
  system.add(MakeNeighborCriteria({{"maximum_distance", "2"}, {"config", "b"}}));
  system.add(MakeNeighborCriteria({{"maximum_distance", "3"}, {"config", "a"}}));
  EXPECT_EQ(2, static_cast<int>(system.neighbor_criteria(0).size()));
  EXPECT_EQ(1, static_cast<int>(system.neighbor_criteria(1).size()));
  EXPECT_NEAR(1, system.neighbor_criteria(0, 0).maximum_distance(), 1e-14);
  EXPECT_NEAR(3, system.neighbor_criteria(1, 0).maximum_distance(), 1e-14);
  EXPECT_NEAR(2, system.neighbor_criteria(0, 1).maximum_distance(), 1e-14);
  TRY(
    system.add(MakeNeighborCriteria({{"config", "c"}}));
    CATCH_PHRASE("Unrecognized Configuration name:c");
  );
}

// LONG because precise averages are required to test detailed balance.
TEST(MonteCarlo, avb_dimer_LONG) {
  const int num_trials = 1e6;
  auto equivalent = [](const MonteCarlo& mc0, const MonteCarlo& mc1) {
    for (const int index : {0, 1}) {
      const Accumulator& acc0 = mc0.analyze(index).accumulator();
      const Accumulator& acc1 = mc1.analyze(index).accumulator();
      INFO(acc0.str() << " " << acc1.str());
      EXPECT_TRUE(acc0.is_equivalent(acc1, 4., 0, true));
    }
  };
  auto nvt = dimer_avb_test("", "", "", 1, num_trials);
  auto muvt = dimer_avb_test("TrialTransfer", "", "", 1, num_trials);
  for (const int num_steps : {1, 3}) {
    INFO("num_steps " << num_steps);
    for (const std::string trial : {"TrialAVB2", "TrialAVB4"}) {
      equivalent(*nvt, *dimer_avb_test(trial, "D2", "D1", num_steps, num_trials));
    }
    equivalent(*muvt, *dimer_avb_test("TrialTransferAVB", "D2", "D1", num_steps,
                                      num_trials));
  }
}

TEST(MonteCarlo, binaryavb) {
  auto mc = std::make_unique<MonteCarlo>();
  mc->set(MakeRandomMT19937({{"seed", "12345"}}));
  mc->add(MakeConfiguration({
    {"xyz_file", "../plugin/cluster/test/data/ab.xyz"},
    {"particle_type", "A:../plugin/cluster/test/data/a.txt,B:../plugin/cluster/test/data/b.txt"}}));
  mc->add(MakeNeighborCriteria({{"site_type0", "A,A,B"}, {"site_type1", "A,B,B"}, {"maximum_distance", "2.075,1.575,1.075"}, {"minimum_distance", "2,1.5,1"}, {"energy_maximum", "1e9,1e9,1e9"}}));
  mc->add(MakeNeighborCriteria({{"site_type0", "A"}, {"site_type1", "A"}, {"maximum_distance", "2.075"}, {"minimum_distance", "2"}}));
  mc->add(MakeNeighborCriteria({{"site_type0", "A"}, {"site_type1", "B"}, {"maximum_distance", "1.575"}, {"minimum_distance", "1.5"}}));
  mc->add(MakeNeighborCriteria({{"site_type0", "B"}, {"site_type1", "B"}, {"maximum_distance", "1.075"}, {"minimum_distance", "1"}}));
  mc->add(MakePotential({{"Model", "LennardJones"}, {"EnergyMap", "EnergyMapNeighborCriteria"}, {"neighbor_index", "0"}}));
  mc->set(MakeThermoParams({{"beta", "0.2"}, {"chemical_potential", "-20."}}));
  mc->set(MakeMetropolis());
  //mc->add(MakeTrialAVB2({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "1"}}));
  //mc->add(MakeTrialAVB2({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "2"}}));
  mc->add(MakeTrialAVB2({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "2"}}));
  //mc->add(MakeTrialAVB2({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "3"}}));
  mc->add(MakeCheckEnergy({{"trials_per_update", "1"}, {"decimal_places", "6"}}));
  //mc->attempt(1);
  auto mc2 = test_serialize_unique(*mc);
  EXPECT_EQ(mc2->configuration().particle(0).type(), 0);
  EXPECT_EQ(mc2->configuration().particle(1).type(), 1);
  mc2->attempt(2);
  EXPECT_EQ(mc2->trials().num_success(), 1);
  EXPECT_NEAR(mc2->trial(0).accept().ln_metropolis_prob(), -6.981754116050470000, 1e-13);
  //INFO("U_new:" << MAX_PRECISION << mc2->trials().trial(0).accept().energy_new());
}

std::unique_ptr<MonteCarlo> binary_avb_test(const bool avb) {
  auto mc = std::make_unique<MonteCarlo>();
//  mc->set(MakeRandomMT19937({{"seed", "12345"}}));
  mc->add(MakeConfiguration({
    {"particle_type", "A:../plugin/cluster/test/data/a.txt,B:../plugin/cluster/test/data/b.txt"},
    {"xyz_file", "../plugin/cluster/test/data/ab5.xyz"}}));
  auto nc0 = MakeNeighborCriteria({{"site_type0", "A,A,B"}, {"site_type1", "A,B,B"}, {"maximum_distance", "5.075,3.575,2.075"}, {"minimum_distance", "2,1.5,1"}, {"energy_maximum", "1e9,1e9,1e9"}});
  mc->add(nc0);
  auto nc1 = MakeNeighborCriteria({{"site_type0", "A"}, {"site_type1", "A"}, {"maximum_distance", "5.075"}, {"minimum_distance", "2"}});
  mc->add(nc1);
  auto nc2 = MakeNeighborCriteria({{"site_type0", "A"}, {"site_type1", "B"}, {"maximum_distance", "3.575"}, {"minimum_distance", "1.5"}});
  mc->add(nc2);
  auto nc3 = MakeNeighborCriteria({{"site_type0", "B"}, {"site_type1", "B"}, {"maximum_distance", "2.075"}, {"minimum_distance", "1"}});
  mc->add(nc3);
  //EXPECT_EQ(mc->system().neighbor_criteria(0, 0).site_type0(), 0);
  //EXPECT_EQ(mc->system().neighbor_criteria(0, 0).site_type1(), 0);
  EXPECT_EQ(mc->system().neighbor_criteria(1, 0).site_type0(), 0);
  EXPECT_EQ(mc->system().neighbor_criteria(1, 0).site_type1(), 0);
  EXPECT_EQ(mc->system().neighbor_criteria(2, 0).site_type0(), 0);
  EXPECT_EQ(mc->system().neighbor_criteria(2, 0).site_type1(), 1);
  EXPECT_EQ(mc->system().neighbor_criteria(3, 0).site_type0(), 1);
  EXPECT_EQ(mc->system().neighbor_criteria(3, 0).site_type1(), 1);
  mc->add(MakePotential({{"Model", "LennardJones"}, {"EnergyMap", "EnergyMapNeighborCriteria"}, {"neighbor_index", "0"}}));
  mc->set(MakeThermoParams({{"beta", "0.2"}, {"chemical_potential", "-20."}}));
  mc->set(MakeMetropolis());
  if (avb) {
    mc->add(MakeTrialAVB2({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "1"}}));
    mc->add(MakeTrialAVB2({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "2"}}));
    mc->add(MakeTrialAVB2({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "2"}}));
    mc->add(MakeTrialAVB2({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "3"}}));
    mc->add(MakeTrialAVB4({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "1"}}));
    mc->add(MakeTrialAVB4({{"particle_type", "A"}, {"site", "A0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "2"}}));
    mc->add(MakeTrialAVB4({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "A"}, {"target_site", "A0"}, {"neighbor_index", "2"}}));
    mc->add(MakeTrialAVB4({{"particle_type", "B"}, {"site", "B0"}, {"target_particle_type", "B"}, {"target_site", "B0"}, {"neighbor_index", "3"}}));
  } else {
    mc->add(MakeTrialTranslate());
  }
  mc->add(MakeCheckEnergy({{"trials_per_update", "1e4"}, {"decimal_places", "6"}}));
  mc->add(MakeEnergy({{"trials_per_write", "1e4"}, {"output_file", "tmp/bavben.csv"}}));
  auto mc2 = test_serialize_unique(*mc);
  mc2->attempt(1e6);
  return mc2;
}

TEST(MonteCarlo, binaryavb_LONG) {
  auto mc_avb = binary_avb_test(true);
  DEBUG(mc_avb->analyze(0).accumulator().str());
  auto mc_noavb = binary_avb_test(false);
  DEBUG(mc_noavb->analyze(0).accumulator().str());
  EXPECT_TRUE(mc_avb->analyze(0).accumulator().is_equivalent(
            mc_noavb->analyze(0).accumulator(), z_factor, 0, true));
}

// Removing multi-site particles requires the correct site in the inverse map.
TEST(MonteCarlo, dimer_transfer_energy_map_neighbor) {
  std::vector<double> energy;
  std::vector<int> num_particles;
  for (const bool use_map : {false, true}) {
    argtype potential = {{"Model", "LennardJones"}};
    if (use_map) {
      potential.insert({"EnergyMap", "EnergyMapNeighbor"});
    }
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "123"}}));
    mc.add(MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "dimer:../particle/dimer.txt"}}));
    mc.add(MakePotential(potential));
    mc.set(MakeThermoParams({{"beta", "0.7"}, {"chemical_potential", "-2"}}));
    mc.set(MakeMetropolis());
    mc.add(MakeTrialTranslate({{"tunable_param", "1"}}));
    mc.add(MakeTrialTransfer({{"particle_type", "dimer"}, {"weight", "2"}}));
    mc.add(MakeCheckEnergy({{"trials_per_update", "100"},
                            {"decimal_places", "8"}}));
    mc.attempt(5e2);
    const Configuration& config = mc.configuration();
    if (use_map) {
      const EnergyMap& map =
        mc.system().potential(0).visit_model().inner().energy_map();
      map.check(config);
      EXPECT_NEAR(mc.criteria().current_energy(), map.total_energy(), 1e-8);
    }
    EXPECT_GT(config.num_particles(), 1);
    energy.push_back(mc.criteria().current_energy());
    num_particles.push_back(config.num_particles());
  }
  // The map should not change the simulation.
  EXPECT_EQ(num_particles[0], num_particles[1]);
  EXPECT_NEAR(energy[0], energy[1], 1e-8);
}

// LJ liquid with translations, transfers and AVB.
TEST(MonteCarlo, energy_map_neighbor_BENCHMARK_LONG) {
  MonteCarlo mc;
  mc.set(MakeRandomMT19937({{"seed", "123"}}));
  mc.add(MakeConfiguration({{"cubic_side_length", "9"},
    {"particle_type", "../particle/lj.txt"}}));
  mc.add(MakePotential({{"Model", "LennardJones"},
                        {"EnergyMap", "EnergyMapNeighbor"}}));
  mc.set(MakeThermoParams({{"beta", "0.8"}, {"chemical_potential", "0"}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialAdd({{"particle_type", "0"}}));
  mc.run(MakeRun({{"until_num_particles", "400"}}));
  mc.run(MakeRemove({{"name", "TrialAdd"}}));
  mc.add(MakeNeighborCriteria({{"maximum_distance", "1.5"},
                               {"minimum_distance", "0.9"}}));
  mc.add(MakeTrialTranslate({{"tunable_param", "0.3"}}));
  mc.add(MakeTrialAVB2({{"neighbor_index", "0"}, {"particle_type", "0"}}));
  mc.add(MakeTrialTransfer({{"particle_type", "0"}}));
  mc.attempt(3e4);
}

}  // namespace feasst
