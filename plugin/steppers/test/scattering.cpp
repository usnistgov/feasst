#include "utils/test/utils.h"
#include "monte_carlo/include/monte_carlo.h"
#include <iterator>
#include <fstream>
#include "steppers/include/scattering.h"

namespace feasst {

TEST(Scattering, serialize) {
  auto an = MakeScattering();
  auto an2 = test_serialize<Scattering, Analyze>(*an);
}

TEST(Scattering, zero_sigma) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "20"},
      {"particle_type", "water:../particle/spce_new.txt"},
      {"add_num_water_particles", "2"}}},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{}}},
    {"Scattering", {{"num_frequency", "2"}, {"trials_per_update", "1"},
      {"trials_per_write", "10"}, {"output_file", "tmp/iq_spce.csv"}}},
    {"Run", {{"num_trials", "10"}}},
  }}, true);
  std::ifstream file("tmp/iq_spce.csv");
  const std::string contents((std::istreambuf_iterator<char>(file)),
                             std::istreambuf_iterator<char>());
  EXPECT_NE(contents.find("q,i,"), std::string::npos);
  EXPECT_EQ(contents.find("nan"), std::string::npos);
}

}  // namespace feasst
