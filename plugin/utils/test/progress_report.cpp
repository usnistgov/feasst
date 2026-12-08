#include <cstdio>
#include <fstream>
#include "utils/test/utils.h"
#include "utils/include/file.h"
#include "utils/include/progress_report.h"

namespace feasst {

TEST(ProgressReport, percent) {
  int num = 1e6;
  ProgressReport report({{"num", str(num)}, {"percent_per_write", "0.01"},
                         {"file_name", "tmp/prog.txt"},
                         {"double_percent_per_write", "0"}});
  ProgressReport report2({{"num", str(num)}, {"percent_per_write", "1e-7"},
                          {"file_name", "tmp/prog2.txt"},
                          {"double_percent_per_write", "1"}});
  for (int i = 0; i < num; ++i) {
    report.check();
    report2.check();
  }
}

// Continue to write every max_percent_per_write after many writes.
TEST(ProgressReport, max_percent_per_write) {
  const std::string file_name = "tmp/prog3.txt";
  std::remove(file_name.c_str());
  const int num = 1e5;
  ProgressReport report({{"num", str(num)}, {"file_name", file_name},
                         {"max_percent_per_write", "0.01"}});
  for (int i = 0; i < num; ++i) report.check();
  // approximately 100 writes, and some more frequent writes in the beginning.
  EXPECT_NEAR(110, num_lines(file_name), 10);
}

}  // namespace feasst
