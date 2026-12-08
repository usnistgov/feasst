#include "utils/test/utils.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "system/include/potential.h"
#include "system/include/lennard_jones.h"
#include "system/include/thermo_params.h"
#include "system/include/long_range_corrections.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_factory.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/metropolis.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"
#include "charge/include/ewald.h"  // required by benchmark.py
#include "opt_lj/include/visit_model_opt_lj.h"
//#include "system/include/energy_map_all.h"

namespace feasst {

TEST(MonteCarlo, NVT_opt_lj_BENCHMARK_LONG) {
  MonteCarlo mc;
  mc.add(MakeConfiguration({{"cubic_side_length", "8"},
                            {"particle_type0", "../particle/lj.txt"}}));
  mc.add(MakePotential(MakeLennardJones()));
  mc.add(MakePotential(MakeLongRangeCorrections()));
  mc.set(MakeThermoParams({{"beta", "1.2"}, {"chemical_potential", "1."}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "1."}}));
  // HWH Perhaps implement as optimized potential instead of optimized VisitModel
  mc.add_to_optimized(MakePotential(MakeLennardJones(), //HWH: prevents ModelEmpty... how to remove?
                                MakeVisitModelOptLJ()));
 //                               MakeVisitModelOptLJ(MakeVisitModelInner(MakeEnergyMapAll()))));
  mc.set(MakeRandomMT19937({{"seed", "1346867550"}}));
  mc.add(MakeTrialTransfer({{"particle_type", "0"}}));
  mc.run(MakeRun({{"until_num_particles", "50"}}));
  mc.run(MakeRemove({{"name", "TrialAdd"}}));
  mc.attempt(1e6);  // 0.18 seconds with 50 on 12/8/26
  //mc.attempt(1e6);  // 3.28s with 50 on 10/16/20 without is_physical (3.03s VERBOSE 0)
  //mc.attempt(1e6);  // 4.1 sec with 50 [5 sec 11/21/19, 4.3 on 1/6/19, 4.5 on 1/30/19 (4.18 VERBOSE_LEVEL=0)]
  // mc.attempt(1e5);  // 15 sec with 450 on slow computer
  //mc.attempt(1e3);
  // DEBUG("\n" << mc.timer_str());
}

// TIP4P water in a rigid ZIF-8 framework, with the visitor of the tutorials.
TEST(MonteCarlo, tip4p_mof_BENCHMARK_LONG) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "34.02324"},
      {"particle_type", "water:../plugin/charge/particle/tip4p.txt,"
        "mof:../plugin/confinement/particle/ZIF8_rep222_PerezPellitero.txt"},
      {"add_num_mof_particles", "1"}, {"cutoff", "12"}}},
    {"Potential", {{"VisitModel", "Ewald"}, {"alpha", str(5.6/34.02324)},
                   {"kmax_squared", "27"}}},
    {"Potential", {{"Model", "ModelTwoBodyFactory"},
      {"models", "LennardJones,ChargeScreened"}, {"erfc_table_size", "2e4"},
      {"VisitModel", "VisitModelCutoffOuter"}}},
    {"Potential", {{"Model", "ChargeScreenedIntra"},
                   {"VisitModel", "VisitModelBond"}}},
    {"Potential", {{"Model", "ChargeSelf"}}},
    {"ThermoParams", {{"beta", "0.1"}, {"chemical_potential", "100,100"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"particle_type", "water"}, {"tunable_param", "0.5"}}},
    {"TrialRotate", {{"particle_type", "water"}, {"tunable_param", "20"}}},
    {"TrialAdd", {{"particle_type", "water"}}},
    {"Run", {{"until_num_particles", "101"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"ThermoParams", {{"beta", "0.4"}, {"chemical_potential", "-26,-26"}}},
    {"TrialTransfer", {{"particle_type", "water"}, {"weight", "2"}}},
    {"CheckEnergy", {{"trials_per_update", str(1e4)}, {"tolerance", str(1e-6)}}},
  }}, true);
  mc->attempt(3.5e4);
}

// The same as above, but with VisitModelFlat.
TEST(MonteCarlo, tip4p_mof_flat_BENCHMARK_LONG) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "34.02324"},
      {"particle_type", "water:../plugin/charge/particle/tip4p.txt,"
        "mof:../plugin/confinement/particle/ZIF8_rep222_PerezPellitero.txt"},
      {"add_num_mof_particles", "1"}, {"cutoff", "12"}}},
    {"Potential", {{"VisitModel", "Ewald"}, {"alpha", str(5.6/34.02324)},
                   {"kmax_squared", "27"}}},
    {"Potential", {{"Model", "ModelTwoBodyFactory"},
      {"models", "LennardJones,ChargeScreened"}, {"erfc_table_size", "2e4"},
      {"VisitModel", "VisitModelFlat"}, {"rigid_particle_type", "mof"}}},
    {"Potential", {{"Model", "ChargeScreenedIntra"},
                   {"VisitModel", "VisitModelBond"}}},
    {"Potential", {{"Model", "ChargeSelf"}}},
    {"ThermoParams", {{"beta", "0.1"}, {"chemical_potential", "100,100"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"particle_type", "water"}, {"tunable_param", "0.5"}}},
    {"TrialRotate", {{"particle_type", "water"}, {"tunable_param", "20"}}},
    {"TrialAdd", {{"particle_type", "water"}}},
    {"Run", {{"until_num_particles", "101"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"ThermoParams", {{"beta", "0.4"}, {"chemical_potential", "-26,-26"}}},
    {"TrialTransfer", {{"particle_type", "water"}, {"weight", "2"}}},
    {"CheckEnergy", {{"trials_per_update", str(1e4)}, {"tolerance", str(1e-6)}}},
  }}, true);
  mc->attempt(3.5e4);
}

}
