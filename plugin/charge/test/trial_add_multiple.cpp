#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/trial_select.h"
#include "charge/include/trial_add_multiple.h"

namespace feasst {

TEST(TrialAddMultiple, serialize) {
  auto add = MakeTrialAddMultiple({{"particle_types", "2,3"},
                                   {"reference_index", "-1"}});
  EXPECT_EQ(add->stage(0).trial_select().particle_type_name(), "2");
  EXPECT_EQ(add->stage(1).trial_select().particle_type_name(), "3");
//  std::stringstream ss;
//  add.serialize(ss);
//  INFO(ss.str());
//  TrialAddMultiple add2(ss);
//  add2.serialize(ss);
//  INFO(ss.str());
  Trial add2 = test_serialize(*add);
}

TEST(TrialAddMultiple, requires_reference) {
  auto run = [](const std::string& trial, const argtype& args) {
    return MakeMonteCarlo({{
      {"Configuration", {{"cubic_side_length", "8"},
        {"particle_type", "a:../particle/lj.txt,b:../particle/atom.txt"}}},
      {"Potential", {{"Model", "LennardJones"}}},
      {"RefPotential", {{"VisitModel", "DontVisitModel"}, {"ref", "noixn"}}},
      {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "-1,-1"}}},
      {"Metropolis", {{}}},
      {trial, args},
      {"CheckEnergy", {{"trials_per_update", "1"}, {"decimal_places", "8"}}},
    }}, true);
  };
  for (const std::string trial : {"Add", "Remove", "Transfer"}) {
    TRY(
      run("Trial" + trial + "Multiple", {{"particle_types", "a,b,b"}});
      CATCH_PHRASE("Multiple requires a reference potential");
    );
  }
  run("TrialTransferMultiple", {{"particle_types", "a"}})->attempt(200);
  auto mc = run("TrialTransferMultiple",
    {{"particle_types", "a,b,b"}, {"ref", "noixn"}});
  mc->attempt(200);
  EXPECT_GT(mc->configuration().num_particles(), 0);
}

}  // namespace feasst
