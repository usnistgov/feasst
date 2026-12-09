#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>
#include "utils/test/utils.h"
#include "utils/include/utils.h"
#if defined(__has_include)
#  if __has_include(<valgrind/valgrind.h>)
#    include <valgrind/valgrind.h>
#  endif
#endif
#ifndef RUNNING_ON_VALGRIND
#  define RUNNING_ON_VALGRIND 0
#endif

namespace feasst {

void expect_same_serialization(const std::string& ser1,
                               const std::string& ser2) {
  if (!RUNNING_ON_VALGRIND || ser1 == ser2) {
    EXPECT_EQ(ser1, ser2);
    return;
  }
  std::stringstream ss1(ser1), ss2(ser2);
  std::string tok1, tok2;
  while (ss1 >> tok1) {
    ASSERT_TRUE(static_cast<bool>(ss2 >> tok2)) << "second is shorter";
    if (tok1 != tok2) {
      char * end1, * end2;
      const double val1 = std::strtod(tok1.c_str(), &end1);
      const double val2 = std::strtod(tok2.c_str(), &end2);
      ASSERT_TRUE(*end1 == '\0' && *end2 == '\0')
        << tok1 << " != " << tok2;
      ASSERT_LE(std::abs(val1 - val2),
                1e-15*std::max(std::abs(val1), std::abs(val2)))
        << tok1 << " != " << tok2;
    }
  }
  EXPECT_FALSE(static_cast<bool>(ss2 >> tok2)) << "second is longer";
}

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
