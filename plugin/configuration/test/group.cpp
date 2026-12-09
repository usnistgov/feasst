#include "utils/test/utils.h"
#include "configuration/include/group.h"
#include "configuration/include/file_particle.h"

namespace feasst {

TEST(Group, site_indices) {
  const ParticleFactory spce = FileParticle().read("../particle/spce.txt");
  EXPECT_EQ(3, spce.particle(0).num_sites());
  const std::vector<int> oxygen = {0}, hydrogen = {1, 2};
  EXPECT_EQ(oxygen, MakeGroup({{"site_type", "0"}})->site_indices(spce, 0));
  EXPECT_EQ(hydrogen, MakeGroup({{"site_type", "1"}})->site_indices(spce, 0));
}

TEST(Group, multiple_particles) {
  auto grp = MakeGroup({{"particle_type", "0,1"}});
  EXPECT_EQ(grp->particle_types().size(), 2);
}

TEST(Group, serialize) {
  auto grp = MakeGroup({{"site_type", "1"},
                        {"particle_type", "0"}});
  grp->add_property("group_name", 0);
  std::stringstream ss;
  grp->serialize(ss);
  Group grp2(ss);
  EXPECT_TRUE(grp2.has_property("group_name"));
  std::stringstream ss2;
  grp2.serialize(ss2);
  EXPECT_EQ(ss.str(), ss2.str());
  const ParticleFactory spce = FileParticle().read("../particle/spce.txt");
  EXPECT_EQ(grp->site_indices(spce, 0), grp2.site_indices(spce, 0));
  std::vector<int> indices = {1, 2};
  EXPECT_EQ(grp->site_indices(spce, 0), indices);

  Group grp3 = test_serialize(*grp);
}

}  // namespace feasst
