#include "utils/test/utils.h"
#include "morph/include/ghost_trial_morph.h"

namespace feasst {

TEST(GhostTrialMorph, serialize) {
  GhostTrialMorph reject;
  auto reject2 = test_serialize_unique(reject);
}

}  // namespace feasst
