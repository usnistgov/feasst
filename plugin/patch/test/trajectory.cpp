#include "monte_carlo/test/trajectory.h"

namespace feasst {

// Only the centers are in the group, and the patches are directors.
void test_patch_trajectory(const std::string& name,
    const std::string& particle_type, const argtype& potential,
    const double expected_energy, const bool test_restart = true) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"}, {"cutoff", "2"},
      {"particle_type", "../plugin/patch/particle/" + particle_type},
      {"group", "centers"}, {"centers_site_type", "0"}}},
    {"Potential", potential},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "-3.6"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialRotate", {{"tunable_param", "40"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory(name, mc.get(), 2000, {expected_energy}, test_restart);
}

TEST(Trajectory, janus_muVT) {
  test_patch_trajectory("janus_muVT", "janus.txt", {{"Model", "SquareWell"},
    {"VisitModelInner", "VisitModelInnerPatch"}, {"group", "centers"},
    {"VisitModel", "VisitModelCell"}, {"min_length", "2"},
    {"cell_group", "centers"}}, -283);
}

TEST(Trajectory, spherocylinder_muVT) {
  test_patch_trajectory("spherocylinder_muVT", "spherocylinder.txt",
    {{"Model", "SquareWell"}, {"VisitModelInner", "Spherocylinder"},
     {"group", "centers"}}, -2);
}

TEST(Trajectory, solid_of_revolution_muVT) {
  test_patch_trajectory("solid_of_revolution_muVT", "one_patch.txt",
    {{"Model", "HardSphere"}, {"VisitModelInner", "SolidOfRevolutionTable"},
     {"group", "centers"},
     {"table_file", "../plugin/patch/test/data/tablek5l1.0d1.txt"}}, 0, false);
}

}  // namespace feasst
