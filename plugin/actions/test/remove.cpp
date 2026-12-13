#include "utils/test/utils.h"
#include "utils/include/arguments.h"
#include "monte_carlo/include/analyze.h"
#include "monte_carlo/include/modify.h"
#include "monte_carlo/include/trial.h"
#include "monte_carlo/include/trial_factory.h"
#include "monte_carlo/include/monte_carlo.h"
#include "actions/include/remove.h"

namespace feasst {

TEST(Remove, serialize) {
  auto remove = std::make_shared<Remove>(argtype({{"name", "something"}}));
  Action remove2 = test_serialize(*remove);
}

TEST(Remove, comma_separated) {
  auto mc = MakeMonteCarlo({{
    {"Configuration", {{"cubic_side_length", "8"}, {"particle_type", "../particle/lj_new.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1."}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{}}},
    {"Log", {{}}},
    {"Movie", {{"output_file", "tmp/hi"}}},
  }}, true);
  EXPECT_EQ(2, mc->num_analyzers());
  MakeRemove({{"name", "Log,Movie"}})->run(mc.get());
  EXPECT_EQ(0, mc->num_analyzers());
}

TEST(Remove, deprecated_remove_trial_analyze_modify) {
  auto mc = MakeMonteCarlo({{
    {"Configuration", {{"cubic_side_length", "8"}, {"particle_type", "../particle/lj_new.txt"}}},
    {"Potential", {{"Model", "LennardJones"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1."}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{}}},
    {"TrialAdd", {{"particle_type", "0"}}},
    {"TrialRemove", {{"particle_type", "0"}}},
    {"Log", {{}}},
    {"Movie", {{"output_file", "tmp/hi"}}},
    {"Tune", {{}}},
    {"CheckEnergy", {{}}},
  }}, true);
  auto parse = [&mc](const std::string& name, const argtype& args) {
    arglist list = {{name, args}};
    mc->parse_args(&list, true);
    EXPECT_TRUE(list.empty());
  };
  parse("RemoveTrial", {});
  parse("RemoveTrial", {{"index", "-1"}, {"all", "false"}});
  EXPECT_EQ(3, mc->trials().num());
  parse("RemoveTrial", {{"index", "1"}});
  EXPECT_EQ(2, mc->trials().num());
  EXPECT_EQ("TrialTranslate", mc->trial(0).class_name());
  EXPECT_EQ("TrialRemove", mc->trial(1).class_name());
  parse("RemoveTrial", {{"name_contains", "Remove"}});
  EXPECT_EQ(1, mc->trials().num());
  EXPECT_EQ(2, mc->num_analyzers());
  EXPECT_EQ(2, mc->num_modifiers());
  parse("RemoveAnalyze", {{"name", "Log"}});
  EXPECT_EQ(1, mc->num_analyzers());
  EXPECT_EQ("Movie", mc->analyze(0).class_name());
  parse("RemoveModify", {{"index", "0"}});
  EXPECT_EQ(1, mc->num_modifiers());
  EXPECT_EQ("CheckEnergy", mc->modify(0).class_name());
  parse("RemoveAnalyze", {{"all", "true"}});
  EXPECT_EQ(0, mc->num_analyzers());
  EXPECT_EQ(1, mc->num_modifiers());
  parse("RemoveModify", {{"all", "true"}});
  EXPECT_EQ(0, mc->num_modifiers());
  EXPECT_EQ(1, mc->trials().num());
  parse("RemoveTrial", {{"all", "true"}});
  EXPECT_EQ(0, mc->trials().num());
}

}  // namespace feasst
