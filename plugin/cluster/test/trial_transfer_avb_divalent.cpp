#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/neighbor_criteria.h"
#include "system/include/visit_model_inner.h"
#include "system/include/lennard_jones.h"
#include "system/include/thermo_params.h"
#include "system/include/potential.h"
#include "system/include/visit_model.h"
#include "system/include/system.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/acceptance.h"
#include "monte_carlo/include/trial_select.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/metropolis.h"
#include "cluster/include/trial_transfer_avb_divalent.h"
#include "cluster/include/trial_add_avb_divalent.h"
#include "cluster/include/trial_remove_avb_divalent.h"
#include "cluster/include/energy_map_neighbor.h"

namespace feasst {

// Seems there is an issue with AVBDivalent prefactors
TEST(TrialTransferAVBDivalent, add_remove) {
  System system;
  system.add(MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "../particle/lj.txt,../particle/atom.txt"}}));
  const Configuration& config = system.configuration();
  system.add(MakePotential(MakeLennardJones(),
    MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  system.energy();
  auto ran = MakeRandomMT19937();
  //ran = MakeRandomMT19937({{"seed", "1591972002"}});
  //ran = MakeRandomMT19937({{"seed", "1580154124"}});
  //ran = MakeRandomMT19937({{"seed", "1607546467"}});
  auto metropolis = MakeMetropolis();
  metropolis->set_current_energy(system.energy());
  metropolis->set_current_energy_profile({0.});
  system.set(MakeThermoParams({
    {"beta", str(1e-6)},
    {"chemical_potential", "2,2"}}));
  system.add(MakeNeighborCriteria({
    {"maximum_distance", "1.5"},
    {"minimum_distance", "1"},
    {"site_type0", "LJ"},
    {"site_type1", "A"},
    {"potential_index", "0"}}));
  const double vol_av = system.neighbor_criteria(0, 0).volume(config.dimension());

  auto add = MakeTrialAddAVBDivalent({
    {"neighbor_index", "0"},
    {"particle_type", "0"},
    {"particle_type_a", "1"},
    {"particle_type_b", "1"}});
  add->precompute(metropolis.get(), &system);
  add->attempt(metropolis.get(), &system, ran.get());
  config.check();
  if (config.num_particles() != 3) return;
  EXPECT_EQ(config.particle(0).type(), 0);
  EXPECT_EQ(config.particle(1).type(), 1);
  EXPECT_EQ(config.particle(2).type(), 1);
  DEBUG(config.site_position_str(0, 0));
  DEBUG(config.site_position_str(1, 0));
  DEBUG(config.site_position_str(2, 0));
  DEBUG(config.site_position_str(1, 0));
  DEBUG(config.site_position_str(2, 0));
  DEBUG(config.site_position_str(3, 0));
  double delta = add->accept().energy_new() - add->accept().energy_old();
  EXPECT_NEAR(add->accept().ln_metropolis_prob(),
    std::log(config.domain().volume()/1.)
    +std::log(vol_av/2.)
    +std::log(vol_av/1.)
    -system.thermo_params().beta()*delta
    +system.thermo_params().beta_mu(0)
    +2*system.thermo_params().beta_mu(1),
    1e-14);

  system.energy();

  DEBUG("**begin remove test**");

  auto remove = MakeTrialRemoveAVBDivalent({
    {"neighbor_index", "0"},
    {"particle_type", "0"},
    {"particle_type_a", "1"},
    {"particle_type_b", "1"}});
  remove->precompute(metropolis.get(), &system);
  EXPECT_EQ(remove->stage(0).select().particle_type(), 0);
  EXPECT_EQ(remove->stage(1).select().particle_type(), 1);
  EXPECT_EQ(remove->stage(2).select().particle_type(), 1);
  remove->attempt(metropolis.get(), &system, ran.get());
  DEBUG(config.site_position_str(0, 0));
  DEBUG(config.site_position_str(1, 0));
  DEBUG(config.site_position_str(2, 0));
  delta = - remove->accept().energy_old();
  EXPECT_NEAR(remove->accept().ln_metropolis_prob(),
    -std::log(config.domain().volume()/1.)
    -std::log(vol_av/2.)
    -std::log(vol_av/1.)
    -system.thermo_params().beta()*delta
    -system.thermo_params().beta_mu(0)
    -2*system.thermo_params().beta_mu(1),
    1e-14);
}

std::shared_ptr<MonteCarlo> divalent(const argtype& args,
    const std::string& anion = "../particle/atom.txt",
    const std::string& site_type1 = "A") {
  argtype trial_args = {{"particle_type", "t"}, {"particle_type_a", "a"},
    {"particle_type_b", "a"}, {"neighbor_index", "1"}};
  trial_args.insert(args.begin(), args.end());
  return MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"},
      {"particle_type", "t:../particle/lj.txt,a:" + anion}}},
    {"Potential", {{"Model", "LennardJones"}, {"EnergyMap", "EnergyMapNeighbor"}}},
    {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"ref", "noixn"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "-3,-3"}}},
    {"Metropolis", {{}}},
    // the trial uses the second, which does not overlap with the first.
    {"NeighborCriteria", {{"maximum_distance", "2.9"}, {"minimum_distance", "2.5"}}},
    {"NeighborCriteria", {{"maximum_distance", "2"}, {"minimum_distance", "0.9"},
      {"site_type0", "LJ"}, {"site_type1", site_type1}}},
    {"TrialTranslate", {{}}},
    {"TrialTransferAVBDivalent", trial_args},
    {"CheckEnergy", {{"trials_per_update", "1"}, {"decimal_places", "8"}}},
  }}, true);
}

TEST(TrialTransferAVBDivalent, monte_carlo) {
  auto mc = divalent({{"ref", "noixn"}});
  const Configuration& config = mc->configuration();
  int num_changed = 0, previous = 0;
  for (int trial = 0; trial < 2000; ++trial) {
    mc->attempt(1);
    const int num = config.num_particles_of_type(0);
    ASSERT_EQ(2*num, config.num_particles_of_type(1));
    if (num != previous) ++num_changed;
    previous = num;
  }
  EXPECT_GT(num_changed, 20);
  test_serialize_unique(*mc)->attempt(100);
  TRY(
    divalent({});
    CATCH_PHRASE("TrialRemoveAVBDivalent requires a reference potential");
  );
  TRY(
    divalent({{"ref", "noixn"}}, "../particle/dimer.txt", "D");
    CATCH_PHRASE("only implemented for particles with one site");
  );
  TRY(
    divalent({{"ref", "noixn"}}, "../particle/atom.txt", "LJ")->attempt(100);
    CATCH_PHRASE("requires NeighborCriteria with a different site_type0");
  );
}

}  // namespace feasst
