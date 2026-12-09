#include "utils/test/utils.h"
#include "math/include/accumulator.h"
#include "math/include/constants.h"
#include "monte_carlo/include/analyze.h"
#include "monte_carlo/include/monte_carlo.h"

namespace feasst {

TEST(Chirality2D, count_positive_in_group) {
  // left turns are positive and right turns are negative.
  const std::vector<std::string> groups = {"0", "1", "2"};
  const std::vector<double> expected = {1, 1, 0};
  for (int i = 0; i < 3; ++i) {
    auto mc = MakeMonteCarlo({{
      {"RandomMT19937", {{"seed", "123"}}},
      {"Configuration", {{"side_length", "20,20"},
        {"particle_type", "left:../plugin/steppers/test/data/left2d.txt,"
                          "right:../plugin/steppers/test/data/right2d.txt"},
        {"add_num_left_particles", "1"}, {"add_num_right_particles", "1"},
        {"group", "gl,gr"}, {"gl_particle_type", "left"},
        {"gr_particle_type", "right"}}},
      {"Potential", {{"VisitModel", "DontVisitModel"}}},
      {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1,1"}}},
      {"Metropolis", {{}}},
      {"TrialTranslate", {{}}},
      {"Chirality2D", {{"group", groups[i]}, {"output_file", "tmp/chirality.csv"}}},
      {"Run", {{"num_trials", "10"}}},
    }}, true);
    EXPECT_NEAR(expected[i], mc->analyze(0).accumulator().average(), NEAR_ZERO);
  }
}

}  // namespace feasst
