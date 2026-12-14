#include <cmath>
#include <memory>
#include <string>
#include "utils/test/utils.h"
#include "math/include/position.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "system/include/model_two_body.h"
#include "system/include/model_three_body.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/metropolis.h"
#include "steppers/include/check_energy.h"
#include "many_body/include/stillinger_weber.h"

namespace feasst {

TEST(StillingerWeber, serialize) {
  auto model = std::make_unique<StillingerWeber>(argtype({{"sw_lambda", "1"}, {"sw_theta_degrees", "90"}}));
  auto model2 = test_serialize_unique(*model);
}

// A serialized copy has the same parameters, tables and two body model.
TEST(StillingerWeber, serialize_after_precompute) {
  for (const std::string table_size : {"0", "1e4"}) {
    Configuration config({{"cubic_side_length", "20"},
      {"particle_type", "mw:../plugin/many_body/particle/mw.txt"}});
    auto model = std::make_unique<StillingerWeber>(argtype({
      {"sw_lambda", "24.673877"}, {"sw_theta_degrees", "106.2403"},
      {"sw_table_size", table_size}}));
    model->precompute(&config, config.get_model_params());
    auto model2 = test_serialize_unique(*model);
    model2->restore_derived(&config, config.get_model_params());
    EXPECT_TRUE(model2->get_two_body() != NULL);
    EXPECT_EQ(model->get_two_body()->class_name(),
              model2->get_two_body()->class_name());
    const ModelParams& params = config.model_params();
    const Position r12({2.5, 0.3, -0.2}), r13({-0.7, 2.9, 0.4});
    const double en3 = model->energy3body(r12, r13, r12.squared_distance(),
      r13.squared_distance(), 0, 0, 0, params);
    EXPECT_GT(std::abs(en3), 1e-3);
    EXPECT_EQ(en3, model2->energy3body(r12, r13, r12.squared_distance(),
      r13.squared_distance(), 0, 0, 0, params));
    const double en2 = model->get_two_body()->energy(
      r12.squared_distance(), 0, 0, params);
    EXPECT_GT(std::abs(en2), 1e-3);
    EXPECT_EQ(en2, model2->get_two_body()->energy(
      r12.squared_distance(), 0, 0, params));
  }
}

// A simulation that is restarted from its serialization continues exactly as
// the original.
void test_stillinger_weber_restart(const std::vector<std::string>& table_sizes) {
  for (const std::string& table_size : table_sizes) {
    auto mc = std::make_unique<MonteCarlo>();
    mc->set(MakeRandomMT19937({{"seed", "123"}}));
    mc->add(MakeConfiguration({{"cubic_side_length", "20"},
      {"particle_type", "mw:../plugin/many_body/particle/mw.txt"}}));
    mc->add(MakePotential({{"Model", "StillingerWeber"}}));
    mc->add_to_optimized(MakePotential({{"Model", "StillingerWeber"},
      {"VisitModel", "VisitModelCell"}, {"sw_table_size", table_size}}));
    mc->set(MakeThermoParams({{"beta", "0.4"},
                              {"chemical_potential", "-20."}}));
    mc->set(MakeMetropolis());
    mc->add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "0.5"}}));
    mc->add(MakeTrialTransfer({{"particle_type", "mw"}, {"weight", "4."}}));
    mc->add(MakeCheckEnergy({{"trials_per_update", "100"},
                             {"tolerance", "1e-2"}}));
    mc->attempt(1e3);
    EXPECT_GT(mc->configuration().num_particles(), 10);
    auto mc2 = test_serialize_unique(*mc);
    mc->attempt(1e3);
    mc2->attempt(1e3);
    EXPECT_EQ(mc->configuration().num_particles(),
              mc2->configuration().num_particles());
    EXPECT_EQ(mc->criteria().current_energy(),
              mc2->criteria().current_energy());
  }
}

TEST(MonteCarlo, stillinger_weber_restart) {
  test_stillinger_weber_restart({"1e4"});
}

TEST(MonteCarlo, stillinger_weber_restart_LONG) {
  test_stillinger_weber_restart({"0", "1e4"});
}

}  // namespace feasst
