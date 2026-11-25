#include <atomic>
#include "utils/include/revision.h"

namespace feasst {

uint64_t new_revision() {
  static std::atomic<uint64_t> revision(0);
  return ++revision;
}

}  // namespace feasst
