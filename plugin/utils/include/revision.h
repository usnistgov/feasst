#ifndef FEASST_UTILS_REVISION_H_
#define FEASST_UTILS_REVISION_H_

#include <cstdint>

namespace feasst {

/**
  Return a new revision number, which is larger than any number returned
  before, in any thread.

  Objects store a revision number for data that may change, and replace it
  with a new one whenever the data changes. A cache may then store the number
  instead of a copy of the data: the data is the same as when the cache was
  made if, and only if, the number is the same.
 */
uint64_t new_revision();

}  // namespace feasst

#endif  // FEASST_UTILS_REVISION_H_
