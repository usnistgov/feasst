#include "utils/test/utils.h"

namespace feasst {

TEST(MACROS, FEASST_VERSION) {
  std::cout << FEASST_VERSION << std::endl;
}

TEST(MACROS, FEASST_INSTALL_DIR) {
  std::cout << install_dir() << std::endl;
  EXPECT_EQ(find_install_dir(), install_dir());
  setenv("FEASST_DIR", "/tmp/feasst_dir", 1);
  EXPECT_EQ(find_install_dir(), "/tmp/feasst_dir");
  unsetenv("FEASST_DIR");
}

}  // namespace feasst
