#include "monte_carlo/test/trajectory.h"

namespace feasst {

TEST(Trajectory, lj_2d_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"side_length", "8,9"},
      {"particle_type", "../particle/atom2d.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "-2.3"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("lj_2d_muVT", mc.get(), 2000, {-4.67394789810273});
}

TEST(Trajectory, lj_triclinic_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"side_length", "8,9,10"},
      {"xy", "1"}, {"xz", "0.5"}, {"yz", "-1"},
      {"particle_type", "../particle/lj.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}}},
    {"ThermoParams", {{"beta", "0.7"}, {"chemical_potential", "-4"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("lj_triclinic_muVT", mc.get(), 2000, {-61.3297284175633});
}

TEST(Trajectory, trimer_cell_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "12"}, {"cutoff", "3"},
      {"particle_type", "../particle/trimer_0.4L.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"OptPotential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelCell"}, {"min_length", "3"}}},
    {"ThermoParams", {{"beta", "0.5"}, {"chemical_potential", "-11"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialRotate", {{"tunable_param", "40"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("trimer_cell_muVT", mc.get(), 2000, {-5.55615001584786});
}

TEST(Trajectory, lj_NPT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "10"}, {"cutoff", "2"},
      {"particle_type", "../particle/lj.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"Potential", {{"VisitModel", "LongRangeCorrections"}}},
    {"ThermoParams", {{"beta", "0.8"}, {"chemical_potential", "10"},
                      {"pressure", "0.2"}}},
    {"Metropolis", {{}}},
    {"TrialAdd", {{"particle_type", "0"}}},
    {"Run", {{"until_num_particles", "40"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialVolume", {{"tunable_param", "0.05"}, {"weight", "0.025"}}},
  }}, true);
  test_trajectory("lj_NPT", mc.get(), 2000, {-23.5155248140891});
}

// The cells are built again after each change in volume.
TEST(Trajectory, lj_cell_NPT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "10"}, {"cutoff", "2"},
      {"particle_type", "../particle/lj.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"OptPotential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelCell"}, {"min_length", "2"}}},
    {"ThermoParams", {{"beta", "0.8"}, {"chemical_potential", "10"},
                      {"pressure", "0.2"}}},
    {"Metropolis", {{}}},
    {"TrialAdd", {{"particle_type", "0"}}},
    {"Run", {{"until_num_particles", "100"}}},
    {"Remove", {{"name", "TrialAdd"}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialVolume", {{"tunable_param", "0.05"}, {"weight", "0.01"}}},
  }}, true);
  test_trajectory("lj_cell_NPT", mc.get(), 2000, {-81.010288449883});
}

TEST(Trajectory, lj_cell_triclinic_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"side_length", "12,12,12"}, {"cutoff", "2"},
      {"xy", "2"}, {"xz", "2"}, {"yz", "-2"},
      {"particle_type", "../particle/lj.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"OptPotential", {{"Model", "LennardJones"},
      {"VisitModel", "VisitModelCell"}, {"min_length", "2"}}},
    {"ThermoParams", {{"beta", "0.7"}, {"chemical_potential", "-3"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("lj_cell_triclinic_muVT", mc.get(), 2000,
    {-203.622243327554});
}

}  // namespace feasst
