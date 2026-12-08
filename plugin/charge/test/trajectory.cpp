#include "monte_carlo/test/trajectory.h"

namespace feasst {

TEST(Trajectory, spce_ewald_muVT) {
  auto mc = MakeMonteCarlo({{
    {"RandomModulo", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "20"}, {"cutoff", "9"},
      {"particle_type", "../particle/spce.txt"}}},
    {"Potential", {{"VisitModel", "Ewald"}, {"alpha", str(5.6/20)},
                   {"kmax_squared", "27"}}},
    {"Potential", {{"Model", "ModelTwoBodyFactory"},
      {"models", "LennardJones,ChargeScreened"},
      {"VisitModel", "VisitModelCutoffOuter"}}},
    {"Potential", {{"Model", "ChargeScreenedIntra"},
                   {"VisitModel", "VisitModelBond"}}},
    {"Potential", {{"Model", "ChargeSelf"}}},
    {"ThermoParams", {{"beta", "0.2"}, {"chemical_potential", "-36"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "0.5"}}},
    {"TrialRotate", {{"tunable_param", "40"}}},
    {"TrialTransfer", {{"particle_type", "0"}, {"weight", "4"}}},
  }}, true);
  test_trajectory("spce_ewald_muVT", mc.get(), 2000, {-0.612146286883672});
}

}  // namespace feasst
