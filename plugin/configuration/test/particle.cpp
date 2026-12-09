#include "utils/test/utils.h"
#include "configuration/include/file_particle.h"

namespace feasst {

TEST(Particle, check) {
  Particle particle;
  particle.add_site();
  particle.add_site();
  ParticleFactory particles;
  TRY(
    particles.add(particle, std::vector<Position>{Position(std::vector<double>{0., 0., 0.}),
                                             Position(std::vector<double>{0., 0.})},
                  std::vector<int>{0, 0}, std::vector<std::string>(2),
                  std::vector<Properties>(2));
    CATCH_PHRASE("mix of 2D and 3D");
  );
}

TEST(Particle, bond) {
  Particle chain = FileParticle().read("../particle/chain10.txt").particle(0);
  TRY(
    chain.bond(9, 10);
    CATCH_PHRASE("site:10 is > number of sites");
  );
  EXPECT_EQ(0, chain.bond(9, 8).type());
  EXPECT_EQ(8, chain.bond_neighbors(9)[0]);
  EXPECT_EQ(9, chain.bond_neighbors(8)[1]);
  EXPECT_EQ(7, chain.bond_neighbors(8)[0]);
  EXPECT_EQ(0, chain.bond_neighbors(1)[0]);
  EXPECT_EQ(2, chain.bond_neighbors(1)[1]);

  // serialize
  Particle chain2 = test_serialize(chain);
  EXPECT_EQ(10, chain2.num_sites());
  EXPECT_EQ(9, chain2.num_bonds());
  EXPECT_EQ(0, chain2.bond(9, 8).type());
}

TEST(Particle, angle) {
  Particle spce = FileParticle().read("../particle/spce.txt").particle(0);
  EXPECT_EQ(0, spce.angle(1, 0, 2).type());
  EXPECT_EQ(0, spce.angle(1, 2, 0).type());
  EXPECT_EQ(0, spce.angle(0, 1, 2).type());
  Particle spce2 = test_serialize(spce);
}

}  // namespace feasst
