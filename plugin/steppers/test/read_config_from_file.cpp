#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/criteria.h"
#include "steppers/include/read_config_from_file.h"
#include "math/include/constants.h"

namespace feasst {

TEST(ReadConfigFromFile, test) {
  auto mc = MakeMonteCarlo({{
    {"Configuration", {
      {"particle_type", "../plugin/steppers/test/data/mab.txt"},
      {"xyz_euler_file", "../plugin/steppers/test/data/nvt0.xyze"},
    }},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1"}}},
    {"Metropolis", {{}}},
    {"ReadConfigFromFile", {{"input_file", "../plugin/steppers/test/data/nvt0.xyze"}, {"euler", "true"}}},
  }}, true);
  const Configuration& config = mc->configuration();
  EXPECT_NEAR(-101.14905, config.site_position(0, 0).coord(0), NEAR_ZERO);
  EXPECT_NEAR(0.96721814, config.site_euler(0, 0).phi(), NEAR_ZERO);
  mc->attempt(1);
  EXPECT_FALSE(mc->criteria().is_complete());
  EXPECT_NEAR(-9.6221562, config.site_position(0, 0).coord(0), NEAR_ZERO);
  EXPECT_NEAR(1.2059475, config.site_euler(0, 0).theta(), NEAR_ZERO);
  mc->attempt(1);
  EXPECT_FALSE(mc->criteria().is_complete());
  EXPECT_NEAR(215.82084, config.site_position(0, 0).coord(0), NEAR_ZERO);
  EXPECT_NEAR(2.6758224, config.site_euler(0, 4).psi(), NEAR_ZERO);
  mc->attempt(1);
  EXPECT_TRUE(mc->criteria().is_complete());
}

}  // namespace feasst
