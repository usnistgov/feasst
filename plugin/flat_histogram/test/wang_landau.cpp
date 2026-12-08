#include "utils/test/utils.h"
#include "math/include/histogram.h"
#include "flat_histogram/include/macrostate_num_particles.h"
#include "flat_histogram/include/wang_landau.h"

namespace feasst {

TEST(WangLandau, args) {
  TRY(
    MakeWangLandau();
    CATCH_PHRASE("key(min_flatness) is required");
  );
}

TEST(WangLandau, serialize) {
  auto bias = MakeWangLandau({{"min_flatness", "2"}});
  auto bias2 = test_serialize_unique(*bias);
}

TEST(WangLandau, flatness_includes_last_macrostate) {
  auto bias = MakeWangLandau({{"min_flatness", "1"},
                              {"min_visit_per_macro", "10"}});
  const Histogram hist({{"width", "1"}, {"max", "3"}});
  const MacrostateNumParticles macro(hist, argtype());
  ASSERT_EQ(hist.size(), 4);
  bias->resize(hist);
  for (int state = 0; state < 3; ++state) {
    for (int i = 0; i < 20; ++i) {
      bias->update(state, state, 0., true, false, macro);
    }
  }
  bias->infrequent_update(macro);
  EXPECT_EQ(bias->num_flatness(), 0);
  EXPECT_FALSE(bias->is_complete());
  for (int i = 0; i < 20; ++i) bias->update(3, 3, 0., true, false, macro);
  bias->infrequent_update(macro);
  EXPECT_EQ(bias->num_flatness(), 1);
  EXPECT_TRUE(bias->is_complete());
}

}  // namespace feasst
