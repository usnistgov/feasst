#include "utils/test/utils.h"
#include "utils/include/timer_rdtsc.h"

namespace feasst {

// Erase an index while timing a different index.
TEST(TimerRDTSC, erase) {
  TimerRDTSC timer(3);
  timer.start(2);
  timer.erase(0);
  timer.start(-1);
  const std::vector<double> percents = timer.percents();
  ASSERT_EQ(2, percents.size());
  #ifdef IS_X86
    EXPECT_EQ(0., percents[0]);
    EXPECT_EQ(100., percents[1]);
  #endif
}

}  // namespace feasst
