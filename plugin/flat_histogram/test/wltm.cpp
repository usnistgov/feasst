#include "utils/test/utils.h"
#include "math/include/histogram.h"
#include "flat_histogram/include/macrostate_num_particles.h"
#include "flat_histogram/include/wang_landau.h"
#include "flat_histogram/include/transition_matrix.h"
#include "flat_histogram/include/wltm.h"

namespace feasst {

TEST(WLTM, serialize) {
  auto bias = MakeWLTM({{"collect_flatness", "1"},
                        {"min_flatness", "2"},
                        {"min_sweeps", "3"}});
//  bias->resize(Histogram({{"width", "1"}, {"max", "1"}}));
//  bias->update(0, 0, 0., false, true);
  auto bias2 = test_serialize_unique(*bias);
}

// Sweeps are counted while WangLandau is still the bias (stage 2), so that
// Steppers with start_after_cycle do not miss an entire simulation when
// min_sweeps is reached before min_flatness.
TEST(WLTM, num_cycles_before_min_flatness) {
  auto bias = MakeWLTM({{"collect_flatness", "1"},
                        {"min_flatness", "2"},
                        {"min_visit_per_macro", "10"},
                        {"new_sweep", "1"},
                        {"min_sweeps", "5"}});
  const Histogram hist({{"width", "1"}, {"max", "1"}});
  const MacrostateNumParticles macro(hist, argtype());
  bias->resize(hist);
  auto sweep = [&](const int num) {
    for (int i = 0; i < num; ++i) {
      bias->update(0, 1, 0., true, true, macro);
      bias->update(1, 0, 0., true, true, macro);
    }
  };
  // stage 1
  sweep(20);
  EXPECT_EQ(bias->num_cycles(-1, macro), 0);
  bias->infrequent_update(macro);
  // stage 2
  sweep(20);
  EXPECT_EQ(bias->phase(), 0);
  EXPECT_EQ(bias->num_cycles(-1, macro), 20);
  EXPECT_EQ(bias->num_cycles(0, macro), 20);
  EXPECT_FALSE(bias->is_complete());
  EXPECT_FALSE(bias->is_adjust_allowed(macro));
  // stage 3
  bias->infrequent_update(macro);
  sweep(1);
  EXPECT_EQ(bias->phase(), 1);
  EXPECT_EQ(bias->num_cycles(-1, macro), 21);
  EXPECT_TRUE(bias->is_complete());
}

}  // namespace feasst
