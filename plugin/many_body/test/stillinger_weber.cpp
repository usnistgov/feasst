#include "utils/test/utils.h"
#include "system/include/model_three_body.h"
#include "many_body/include/stillinger_weber.h"

namespace feasst {

TEST(StillingerWeber, serialize) {
  auto model = std::make_unique<StillingerWeber>(argtype({{"sw_lambda", "1"}, {"sw_theta_degrees", "90"}}));
  auto model2 = test_serialize_unique(*model);
}

}  // namespace feasst
