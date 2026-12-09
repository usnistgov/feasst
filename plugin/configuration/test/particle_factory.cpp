#include "utils/test/utils.h"
#include "configuration/test/config_utils.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/file_particle.h"

namespace feasst {

TEST(ParticleFactory, site_types) {
  ParticleFactory particles;
  particles.add(FileParticle().read("../particle/atom.txt"), 0);
  particles.add(FileParticle().read("../particle/spce.txt"), 0);
  //EXPECT_EQ(2, particles.num_site_types());
  EXPECT_EQ(0, particles.site_type(0, 0));
  EXPECT_EQ(0, particles.site_type(1, 0));
  EXPECT_EQ(1, particles.site_type(1, 1));
  EXPECT_EQ(1, particles.site_type(1, 2));
  TRY(
    particles.add("../particle/atom.txt");
    CATCH_PHRASE("particles by file");
  );
}

TEST(ParticleFactory, unique_particles) {
  ParticleFactory particles;
  particles.unique_particles();
  particles.add("../particle/atom.txt");
  particles.add("../particle/spce.txt");
  ParticleFactory part2 = test_serialize(particles);
  EXPECT_EQ(2, part2.num_particle_types());
  EXPECT_EQ(3, part2.num_site_types());
  EXPECT_EQ(1, part2.num_bond_types());
  EXPECT_EQ(1, part2.num_angle_types());
  EXPECT_EQ(0, part2.particle(0).type());
  EXPECT_EQ(0, part2.site_type(0, 0));
  EXPECT_EQ(1, part2.particle(1).type());
  EXPECT_EQ(1, part2.site_type(1, 0));
  EXPECT_EQ(2, part2.site_type(1, 1));
  EXPECT_EQ(2, part2.site_type(1, 2));
  EXPECT_EQ(-0.333313247568237000, part2.site_position(1, 2).coord(0));
}

}  // namespace feasst
