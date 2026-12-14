#include "utils/test/utils.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "system/include/potential.h"
#include "system/include/lennard_jones.h"
#include "system/include/thermo_params.h"
#include "system/include/long_range_corrections.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_factory.h"
#include "monte_carlo/include/trial_add.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/metropolis.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"
#include "charge/include/ewald.h"  // required by benchmark.py
#include "opt_lj/include/visit_model_flat.h"  // required by benchmark.py
//#include "cluster/include/energy_map_neighbor.h"

namespace feasst {

// TIP4P water in a rigid ZIF-8 framework, with the visitor of the tutorials.
TEST(MonteCarlo, tip4p_mof_BENCHMARK_LONG) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "34.02324"},
      {"particle_type", "water:../plugin/charge/particle/tip4p.txt,"
        "mof:../plugin/confinement/particle/ZIF8_rep222_PerezPellitero.txt"},
      {"distinct_site_types", "mof"},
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
      {"distinct_site_types", "mof"},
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
