#include <cmath>  // pow
#include "utils/include/serialize_extra.h"
#include "utils/test/utils.h"
#include "configuration/include/model_params.h"
#include "models/include/lennard_jones_cut_shift.h"
#include "configuration/include/configuration.h"

namespace feasst {

TEST(LennardJonesCutShift, analytical) {
  auto config = MakeConfiguration({{"particle_type", "../particle/lj_new.txt"}});
  auto shift = std::make_shared<LennardJonesCutShift>();
  shift->precompute(config.get(), config->get_model_params());
  EXPECT_NEAR(0., shift->energy(3*3, 0, 0, config->model_params()), NEAR_ZERO);
  EXPECT_NEAR(-0.010837449391761200, shift->energy(2.5*2.5, 0, 0, config->model_params()), NEAR_ZERO);
}

TEST(LennardJonesCutShift, analytical_delta) {
  auto config = MakeConfiguration({{"particle_type", "../plugin/models/particle/ljdelta.txt"}});
  //auto shift = std::make_shared<LennardJonesAlpha>();
  auto shift = std::make_shared<LennardJonesCutShift>();
  shift->precompute(config.get(), config->get_model_params());
  EXPECT_NEAR(0, shift->energy(2.9999999999999999999999*2.9999999999999999999999, 0, 0, config->model_params()), NEAR_ZERO);
  EXPECT_NEAR(-0.15885125916246515 - -0.0021747803916549908,
    shift->energy(1.2*1.2, 0, 0, config->model_params()), NEAR_ZERO);
}

//TEST(LennardJonesCutShift, wca) {
//  auto config = MakeConfiguration({{"particle_type", "../particle/lj.txt"}});
//  auto wca = std::make_shared<LennardJonesCutShift>();
//  ModelParams wca_params = deep_copy(config->model_params());
//  EXPECT_NEAR(3., config->model_params().select("cutoff").mixed_values()[0][0], NEAR_ZERO);
//  wca->set_wca(0, 0, &wca_params);
//  EXPECT_NEAR(3., config->model_params().select("cutoff").mixed_values()[0][0], NEAR_ZERO);
//  EXPECT_NEAR(1.122462048309373, wca_params.select("cutoff").mixed_values()[0][0], NEAR_ZERO);
//  wca->precompute(config.get());
//  const double r_wca = std::pow(2, 1./6.);
//  EXPECT_NEAR(0., wca->energy(r_wca*r_wca, 0, 0, wca_params), NEAR_ZERO);
//  EXPECT_NEAR(1., wca->energy(1., 0, 0, wca_params), NEAR_ZERO);
//}

TEST(LennardJonesCutShift, serialize) {
  auto config = MakeConfiguration({{"particle_type", "../particle/spce_new.txt"}});
  auto shift = MakeLennardJonesCutShift({{"alpha", "12"},
                                         {"hard_sphere_threshold", "0.3"}});
  shift->precompute(config.get(), config->get_model_params());
  std::shared_ptr<Model> model2 = test_serialize<LennardJonesCutShift, Model>(*shift,
    "LennardJonesCutShift 2094 4 3 0 2 763 0.089999999999999997 714 12 -1 -1 1.0594630943592953 644 energy_at_cutoff 4796 2 0 0 0 2 2 -2.6332331818264547e-06 0 2 0 0 0 2 2 1 1 2 1 1 ");
}

TEST(LennardJonesCutShift, analytical_lambda) {
  auto config = MakeConfiguration({{"particle_type", "../plugin/models/particle/ljlambda.txt"}});
  auto shift = MakeLennardJonesCutShift();
  shift->precompute(config.get(), config->get_model_params());
  EXPECT_NEAR(-0.002739720872119390 - -0.001087390195827500, shift->energy(2.5*2.5, 0, 0, config->model_params()), NEAR_ZERO);
  EXPECT_NEAR(NEAR_ZERO, shift->energy(3*3, 0, 0, config->model_params()), NEAR_ZERO);
}

TEST(LennardJonesCutShift, set_wca_with_delta_sigma) {
  auto config = MakeConfiguration({{"cubic_side_length", "10"},
    {"particle_type", "../plugin/models/particle/ljdelta.txt"}});
  ModelParams params = config->model_params();
  LennardJonesCutShift wca;
  wca.set_wca(0, 0, &params);
  wca.precompute(config.get(), &params);
  // sigma = delta_sigma = 0.5
  const double cutoff = params.select("cutoff").mixed_values()[0][0];
  EXPECT_NEAR(std::pow(2., 1./6.) - 0.5, cutoff, 1e-12);
  EXPECT_NEAR(0., wca.du_dr(cutoff, 0, 0, params), 1e-12);
}

}  // namespace feasst
