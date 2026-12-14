#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "configuration/test/config_utils.h"
#include "configuration/include/configuration.h"

namespace feasst {

TEST(ModelParam, serialize) {
  ModelParam param;
  ModelParam param2 = test_serialize(param);
}

TEST(ModelParams, serialize) {
  ModelParams param;
  ModelParams param2 = test_serialize(param);
}

TEST(ModelParams, size) {
  feasst::Configuration config;
  config.add_particle_type("../particle/chain10.txt");
  EXPECT_EQ(1, config.model_params().size());
}

TEST(ModelParams, max) {
  feasst::Configuration config;
  config.add_particle_type("../particle/spce.txt");
  EXPECT_EQ(2, config.model_params().size());
  EXPECT_EQ(config.model_params().select("epsilon").mixed_max(), 0.650169581);
  EXPECT_EQ(config.model_params().select("charge").mixed_max(), 0.8476*0.8476);
  EXPECT_EQ(config.model_params().select("charge").max(), 0.4238);
  EXPECT_EQ(std::pow(0.8476, 2), config.model_params().select("charge").mixed_values()[0][0]);
  EXPECT_EQ(-0.8476*0.4238, config.model_params().select("charge").mixed_values()[0][1]);
  EXPECT_EQ(-0.8476*0.4238, config.model_params().select("charge").mixed_values()[1][0]);
  EXPECT_EQ(std::pow(0.4238, 2), config.model_params().select("charge").mixed_values()[1][1]);
  config.set_model_param("cutoff", 0, 5);
  EXPECT_EQ(config.model_params().select("cutoff").mixed_max(), 10);
  config.set_model_param("cutoff", 1, 5);
  EXPECT_EQ(config.model_params().select("cutoff").mixed_max(), 5);

  // custom model parameters
  ModelParams params = config.model_params();
  EXPECT_EQ(0.650169581, params.select("epsilon").value(0));
//  TRY(
//    params.select("mistyped");
//    CATCH_PHRASE("not found");
//  );
//  params.add(std::make_shared<ModelParam>());
//  TRY(
//    params.select("ModelParam").value(0);
//    CATCH_PHRASE("size error");
//  );

  // serialize
  ModelParams params2 = test_serialize(params);
  EXPECT_EQ(params.select("charge").mixed_values(), params2.select("charge").mixed_values());
  DEBUG(params2.str());
}

TEST(ModelParams, serialize_mixed) {
  Configuration config;
  config.add_particle_type("../particle/spce.txt");
  config.add_particle_type("../particle/lj.txt");
  ModelParams params = config.model_params();
  EXPECT_EQ(3, params.size());
  params.set("sigma", 0, 2, 1.2345);
  ModelParams params2 = test_serialize(params);
  for (const std::string name : {"epsilon", "sigma", "cutoff", "charge"}) {
    EXPECT_EQ(params.select(name).values(), params2.select(name).values());
    EXPECT_EQ(params.select(name).mixed_values(),
              params2.select(name).mixed_values());
    EXPECT_EQ(params.select(name).mixed_max(),
              params2.select(name).mixed_max());
  }

  // Only the mixed values that differ from the combining rule are stored.
  std::stringstream ss;
  params.select("sigma").serialize(ss);
  EXPECT_EQ(ss.str(), "sigma 4796 3 3.1655578900000001 0 1 1 4 0 2 2 0 2 "
    "1.2344999999999999 1.2344999999999999 1 4 0 2 2 0 6095 ");

  // The override remains after mixing again.
  params2.set("sigma", 1, 2.);
  EXPECT_EQ(1.2345, params2.select("sigma").mixed_value(0, 2));
  EXPECT_EQ(1.5, params2.select("sigma").mixed_value(1, 2));

  // A value of -0 is serialized exactly, so the mixed values are not stored.
  params2.set("charge", 1, -0.);
  std::stringstream ss3;
  params2.select("charge").serialize(ss3);
  EXPECT_EQ(0, static_cast<int>(
    ss3.str().find("charge 4796 3 -0.84760000000000002 -0 0 1 0 0 1 0 ")));
  std::stringstream ss4;
  params2.serialize(ss4);
  ModelParams params3(ss4);
  EXPECT_EQ(params2.select("charge").mixed_values(),
            params3.select("charge").mixed_values());
}

TEST(ModelParam, deserialize_4795) {
  std::stringstream ss("sigma 4795 2 1 3 2 2 1 2.5 2 2.5 3 "
                       "2 2 0 1 2 1 0 6095 ");
  std::shared_ptr<ModelParam> sigma = ModelParam().deserialize(ss);
  EXPECT_EQ(sigma->mixed_values(),
    std::vector<std::vector<double> >({{1., 2.5}, {2.5, 3.}}));
  std::stringstream ss2;
  sigma->serialize(ss2);
  EXPECT_EQ(ss2.str(), "sigma 4796 2 1 3 1 4 0 1 1 0 2 2.5 2.5 1 4 0 1 1 0 "
    "6095 ");
}

}  // namespace feasst
