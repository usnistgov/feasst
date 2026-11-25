#include <set>
#include "utils/test/utils.h"
#include "utils/include/revision.h"

namespace feasst {

TEST(Revision, new_revision) {
  std::set<uint64_t> revisions;
  uint64_t previous = new_revision();
  for (int i = 0; i < 1000; ++i) {
    const uint64_t revision = new_revision();
    EXPECT_GT(revision, previous);
    previous = revision;
    revisions.insert(revision);
  }
  EXPECT_EQ(1000, static_cast<int>(revisions.size()));
}

}  // namespace feasst
