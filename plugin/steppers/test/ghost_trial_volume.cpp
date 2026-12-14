#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "utils/include/io.h"
#include "math/include/accumulator.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/modify.h"
#include "steppers/include/ghost_trial_volume.h"

namespace feasst {

TEST(GhostTrialVolume, serialize) {
  GhostTrialVolume obj;
  test_serialize<GhostTrialVolume, Modify>(obj);
}

TEST(GhostTrialVolume, arguments) {
  TRY(
    GhostTrialVolume obj({{"delta_volume", "1"}, {"delta_volume_fraction", "0.1"}});
    CATCH_PHRASE("cannot both be given");
  );
  TRY(
    GhostTrialVolume obj(argtype({{"delta_volume_fraction", "0"}}));
    CATCH_PHRASE("must be nonzero");
  );
}

// Return the output of an ideal gas with 10 particles in a volume of 1000.
std::vector<double> ideal_gas_pressure(const argtype& args) {
  argtype ghost = {{"trials_per_update", "1"}, {"trials_per_write", "40"},
                   {"output_file", "tmp/ghost_ideal.csv"}};
  ghost.insert(args.begin(), args.end());
  auto mc = std::make_unique<MonteCarlo>();
  mc->begin(arglist({{
    {"Configuration", {{"cubic_side_length", "10"},
      {"particle_type", "lj:../particle/lj.txt"},
      {"add_num_lj_particles", "10"}}},
    {"Potential", {{"Model", "IdealGas"}}},
    {"ThermoParams", {{"beta", "2"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{}}},
    {"GhostTrialVolume", ghost},
    {"Run", {{"num_trials", "40"}}}}}));
  EXPECT_NEAR(1000., mc->configuration().domain().volume(), 1e-8);
  std::ifstream file("tmp/ghost_ideal.csv");
  std::string line;
  std::getline(file, line);
  EXPECT_EQ("average,block_stdev,", line.substr(0, 20));
  std::getline(file, line);
  std::vector<double> values;
  for (const std::string& val : split(line, ',')) {
    if (!val.empty()) values.push_back(std::stod(val));
  }
  return values;
}

// ln((1 + fraction)^N)/beta/(fraction*V)
double ideal_gas_expected(const double fraction) {
  return 10*std::log(1. + fraction)/2./(fraction*1000.);
}

TEST(GhostTrialVolume, ideal_gas) {
  EXPECT_NEAR(ideal_gas_expected(1e-4), ideal_gas_pressure({})[0], 1e-8);
  for (const std::string fraction : {"0.01", "-0.01"}) {
    const std::vector<double> values =
      ideal_gas_pressure({{"delta_volume_fraction", fraction}});
    EXPECT_NEAR(ideal_gas_expected(str_to_double(fraction)), values[0], 1e-8);
    EXPECT_NEAR(0., values[1], 1e-8);
  }
  // the deprecated argument is the absolute volume change
  EXPECT_NEAR(ideal_gas_expected(0.01),
              ideal_gas_pressure({{"delta_volume", "10"}})[0], 1e-8);
}

}  // namespace feasst
