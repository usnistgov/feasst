#ifndef FEASST_TEST_FLAT_HISTOGRAM_LN_PROB_UTILS_H_
#define FEASST_TEST_FLAT_HISTOGRAM_LN_PROB_UTILS_H_

#include <vector>
#include <gtest/gtest.h>
#include "flat_histogram/include/ln_probability.h"

namespace feasst {

/*
  Expect lnpi.delta(i) near ref[i] - ref[i-1] within tol[i-1], for i >= 1.
  Deltas are compared instead of ln_prob, which accumulates the error of all
  deltas through normalization.
 */
inline void expect_delta_ln_prob(const LnProbability& lnpi,
    const std::vector<double>& ref, const std::vector<double>& tol) {
  ASSERT_LE(static_cast<int>(ref.size()), lnpi.size());
  ASSERT_EQ(tol.size() + 1, ref.size());
  for (int i = 1; i < static_cast<int>(ref.size()); ++i) {
    EXPECT_NEAR(lnpi.delta(i), ref[i] - ref[i - 1], tol[i - 1]) << "bin " << i;
  }
}

}  // namespace feasst

#endif  // FEASST_TEST_FLAT_HISTOGRAM_LN_PROB_UTILS_H_
