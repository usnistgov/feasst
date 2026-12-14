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
  EXPECT_EQ(-0.333313247568237000, part2.site_coord(1, 2, 0));
}

// Each particle type is serialized once, with only the site data that differs.
TEST(ParticleFactory, serialize_sites) {
  ParticleFactory types;
  types.add(FileParticle().read("../particle/atom.txt"), 0);
  types.add(FileParticle().read("../particle/spce.txt"), 0);
  ParticleFactory particles;
  for (const int type : {1, 0, 1, 1, 0}) particles.add(types, type);
  particles.set_site_physical(2, 1, false);
  particles.set_euler(3, 2, Euler(0.1, -0., 0.3));
  Properties props = particles.site_properties(1, 0);
  props.add("extra", 1.5);
  particles.replace_properties(1, 0, props);
  ParticleFactory particles2 = test_serialize(particles);
  ASSERT_EQ(particles.num(), particles2.num());
  for (int part = 0; part < particles.num(); ++part) {
    EXPECT_EQ(particles.particle(part).type(),
              particles2.particle(part).type());
    for (int site = 0; site < particles.particle(part).num_sites(); ++site) {
      EXPECT_EQ(particles.site_type(part, site),
                particles2.site_type(part, site));
      EXPECT_EQ(particles.site_name(part, site),
                particles2.site_name(part, site));
      EXPECT_EQ(particles.is_site_physical(part, site),
                particles2.is_site_physical(part, site));
      EXPECT_EQ(particles.site_properties(part, site).names(),
                particles2.site_properties(part, site).names());
      EXPECT_EQ(particles.site_properties(part, site).values(),
                particles2.site_properties(part, site).values());
      Euler euler, euler2;
      particles.site_euler(part, site, &euler);
      particles2.site_euler(part, site, &euler2);
      EXPECT_EQ(euler.phi(), euler2.phi());
      EXPECT_EQ(euler.theta(), euler2.theta());
      EXPECT_EQ(std::signbit(euler.theta()), std::signbit(euler2.theta()));
      EXPECT_EQ(euler.psi(), euler2.psi());
      for (int dim = 0; dim < 3; ++dim) {
        EXPECT_EQ(particles.site_coord(part, site, dim),
                  particles2.site_coord(part, site, dim));
      }
    }
  }
  EXPECT_FALSE(particles2.is_site_physical(2, 1));
  EXPECT_EQ(1.5, particles2.site_properties(1, 0).values().back());
}

}  // namespace feasst
