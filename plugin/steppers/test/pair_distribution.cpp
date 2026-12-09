#include "utils/test/utils.h"
#include "utils/include/io.h"
#include <fstream>
#include "math/include/utils_math.h"
#include "math/include/random_mt19937.h"
#include "math/include/accumulator.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/lennard_jones.h"
#include "system/include/long_range_corrections.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "steppers/include/pair_distribution.h"
#include "steppers/include/check_energy.h"
#include "steppers/include/tune.h"
#include "steppers/include/energy.h"
#include "steppers/include/seek_analyze.h"
#include "steppers/include/seek_modify.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/trial_add.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"

namespace feasst {

TEST(PairDistribution, gr_LONG) {
  MonteCarlo mc;
  //mc.set(MakeRandomMT19937({{"seed", "123"}}));
  //const int num = 2;
  const int num = 500;
  const double density = 0.776;
  mc.add(MakeConfiguration({
    {"cubic_side_length", feasst::str(std::pow(500/density, 1./3.))},
    {"particle_type0", "../particle/lj.txt"}}));
  mc.add(MakePotential(MakeLennardJones()));
  mc.add(MakePotential(MakeLongRangeCorrections()));
  mc.set(MakeThermoParams({{"beta", feasst::str(1./0.85)}, {"chemical_potential", "-6."}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "1."}}));
  mc.add(MakeTrialAdd({{"particle_type", "0"}}));
  mc.run(MakeRun({{"until_num_particles", str(num)}}));
  mc.run(MakeRemove({{"name", "TrialAdd"}}));
  const std::string trials_per = str(1e5);
  mc.attempt(1e6); // equilibrate
//  mc.add(MakeLogAndMovie({{"trials_per_write", trials_per}, {"output_file", "tmp/lj"}}));
  mc.add(MakeCheckEnergy({{"trials_per_update", trials_per}, {"tolerance", str(1e-9)}}));
  mc.add(MakeTune());
  mc.add(MakeEnergy({{"trials_per_write", trials_per}, {"output_file", "tmp/ljen.txt"}}));
  mc.add(MakePairDistribution({
    {"trials_per_update", "100"},
    {"trials_per_write", "10000"},
    {"dr", "0.025"},
    {"output_file", "tmp/gr.txt"},
    {"multistate", "true"},
    {"multistate_aggregate", "false"},
  }));
  EXPECT_EQ(mc.configuration().model_params().select("cutoff").value(0), 3.);
  auto mc2 = test_serialize_unique(mc);
  mc2->attempt(1e6);
  auto mc3 = test_serialize_unique(*mc2);
  auto pd = PairDistribution(mc3->modify(SeekModify().index("PairDistribution", *mc3)[0]).modify(0));
  const grtype& gr = pd.radial(mc3->configuration());
  const Accumulator en = Energy(mc3->analyze(SeekAnalyze().index("Energy", *mc3)[0])).energy();

  // compare with https://mmlapps.nist.gov/srs/LJ_PURE/md.htm
  EXPECT_EQ(gr[43].first, 1.0875);
  EXPECT_NEAR(gr[43].second[0][0], 2.65, 0.2);
  EXPECT_NEAR(en.average()/num, -5.517, 0.075);
}

TEST(PairDistribution, print_intra) {
  auto mc = MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "10"},
      {"particle_type", "trimer:../particle/trimer.txt"},
      {"add_num_trimer_particles", "20"}}},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "4"}}},
    {"PairDistribution", {{"print_intra", "true"}, {"dr", "0.25"},
      {"trials_per_update", "10"}, {"trials_per_write", "1000"},
      {"output_file", "tmp/gr_intra.csv"}}},
    {"Run", {{"num_trials", "1000"}}},
  }}, true);
  // The columns are r,gA-A,hA-A,gA-R,hA-R,gR-R,hR-R
  // The rigid bonds are on the edge of a bin, so sum over all bins.
  std::ifstream file("tmp/gr_intra.csv");
  std::string line;
  std::getline(file, line);
  std::getline(file, line);
  double sum = 0.;
  while (std::getline(file, line)) {
    const std::vector<std::string> cols = split(line, ',');
    if (cols.size() > 4) sum += std::stod(cols[4]);
  }
  EXPECT_NEAR(2., sum, 1e-3);
}

}  // namespace feasst
