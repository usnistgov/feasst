#include <cmath>
#include <limits>
#include "utils/test/utils.h"
#include "utils/include/utils.h"

namespace feasst {
TEST(Utils, is_equal) {
  EXPECT_TRUE(is_equal(1.1, 1.1));
  std::vector<double> val = {1, 2, 3};
  EXPECT_TRUE(is_equal(val, val));
  std::vector<std::vector<double> > val2d;
  val2d.push_back({1, 2, 3});
  val2d.push_back({1, 2, 3});
  EXPECT_TRUE(is_equal(val2d, val2d));
  std::vector<std::vector<double> > vval2d;
  vval2d.push_back({1, 2, 3});
  vval2d.push_back({1, 2});
  EXPECT_FALSE(is_equal(val2d, vval2d));

  const double nan = std::nan(""), inf = std::numeric_limits<double>::infinity();
  EXPECT_FALSE(is_equal(nan, 1.));
  EXPECT_FALSE(is_equal(1., nan));
  EXPECT_FALSE(is_equal(inf, nan));
  EXPECT_TRUE(is_equal(nan, nan));
  EXPECT_TRUE(is_equal(inf, inf));
  EXPECT_FALSE(is_equal(inf, -inf));
  EXPECT_FALSE(is_equal(inf, 1.));

  const std::pair<int, std::vector<double> > pair1 = {1, {1, 2}}, pair2 = {1, {1, 2, 3}};
  EXPECT_TRUE(is_equal(pair1, pair1));
  EXPECT_FALSE(is_equal(pair1, pair2));
  EXPECT_FALSE(is_equal(pair2, pair1));
}

}  // namespace feasst
