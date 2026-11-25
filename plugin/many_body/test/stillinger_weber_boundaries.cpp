#include <cmath>
#include <string>
#include "utils/test/utils.h"
#include "math/include/constants.h"
#include "math/include/position.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "system/include/model_two_body.h"
#include "system/include/model_three_body.h"
#include "system/include/visit_model.h"
#include "many_body/include/stillinger_weber.h"

namespace feasst {

// The energies are zero at the cutoff, where the exponential is infinite,
// and are not undefined at zero distance.
TEST(StillingerWeber, boundaries) {
  const double cutoff = 4.3065;
  const double inside = std::nextafter(cutoff, 0.);
  for (const std::string table : {"0", "1e4"}) {
    auto config = MakeConfiguration({{"cubic_side_length", "20"},
      {"particle_type", "mw:../plugin/many_body/particle/mw.txt"}});
    StillingerWeber model(argtype({{"sw_table_size", table}}));
    model.precompute(config.get(), config->get_model_params());
    const ModelParams& params = config->model_params();
    ModelTwoBody * two_body = model.get_two_body();
    EXPECT_EQ(0., two_body->energy(cutoff*cutoff, 0, 0, params));
    EXPECT_TRUE(std::isfinite(two_body->energy(inside*inside, 0, 0, params)));
    EXPECT_EQ(NEAR_INFINITY, two_body->energy(0., 0, 0, params));
    if (table == "0") {
      EXPECT_EQ(0., two_body->energy(1.2*cutoff*cutoff, 0, 0, params));
    }
    const Position r13({0., 2., 0.});
    const Position zero({0., 0., 0.});
    EXPECT_EQ(0., model.energy3body(Position({cutoff, 0., 0.}), r13,
                                    cutoff*cutoff, 4., 0, 0, 0, params));
    EXPECT_EQ(0., model.energy3body(r13, Position({0., 0., cutoff}),
                                    4., cutoff*cutoff, 0, 0, 0, params));
    const double en = model.energy3body(Position({inside, 0., 0.}), r13,
                                        inside*inside, 4., 0, 0, 0, params);
    EXPECT_TRUE(std::isfinite(en));
    EXPECT_GE(en, 0.);
    EXPECT_EQ(0., model.energy3body(zero, r13, 0., 4., 0, 0, 0, params));
    EXPECT_EQ(0., model.energy3body(r13, zero, 4., 0., 0, 0, 0, params));
    const double en2 = model.energy3body(Position({0., 0., 2.5}), r13,
                                         2.5*2.5, 4., 0, 0, 0, params);
    EXPECT_GT(en2, 0.);
    EXPECT_TRUE(std::isfinite(en2));

    // A pair at exactly the cutoff in a triplet, and an overlap.
    config->add_particle_of_type(0);
    config->add_particle_of_type(0);
    config->add_particle_of_type(0);
    config->update_positions({{0., 0., 0.}, {cutoff, 0., 0.}, {0., 2., 0.}});
    VisitModel visit;
    visit.precompute(config.get(), config->get_model_params());
    visit.compute(&model, params, config.get(), 0);
    EXPECT_TRUE(std::isfinite(visit.energy()));
    config->update_positions({{0., 0., 0.}, {0., 0., 0.}, {0., 2., 0.}});
    visit.compute(&model, params, config.get(), 0);
    EXPECT_GT(visit.energy(), 1e100);
    EXPECT_FALSE(std::isnan(visit.energy()));
  }
}

}  // namespace feasst
