#include <sstream>
#include "utils/test/utils.h"
#include "utils/include/debug.h"

namespace feasst {

TEST(Debug, ASSERT) {
  TRY(
    ASSERT(0, "failure");
    CATCH_PHRASE("failure");
  );
}

TEST(Debug, ERROR) {
  TRY(
    ERROR("failure");
    CATCH_PHRASE("failure");
  );
}

TEST(Debug, WARN_INFO_DEBUG_TRACE) {
  WARN("WARN");
  INFO("INFO");
  DEBUG("DEBUG");
  TRACE("TRACE");
}

TEST(Debug, feasst_dir_trim_) {
  EXPECT_EQ("/feasst/", feasst_dir_trim_("/home/user/feasst/"));
  EXPECT_EQ("/feasst/plugin/utils/src/debug.cpp",
    feasst_dir_trim_("/home/user/feasst/plugin/utils/src/debug.cpp"));
  // a directory with another name is not trimmed
  EXPECT_EQ("/home/user/other/plugin/utils/src/debug.cpp",
    feasst_dir_trim_("/home/user/other/plugin/utils/src/debug.cpp"));
}

// The macro must not hide a variable named ss in the message.
TEST(Debug, message_with_ss) {
  if (VERBOSE_LEVEL >= 3) {
    std::stringstream ss;
    ss << "hello";
    testing::internal::CaptureStdout();
    INFO(ss.str());
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_NE(std::string::npos, output.find("hello"));
  }
}

}  // namespace feasst
