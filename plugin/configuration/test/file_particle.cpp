#include "utils/test/utils.h"
#include "configuration/include/file_particle.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"

namespace feasst {

TEST(FileParticle, data_lj) {
  FileParticle file;
  const ParticleFactory particles = file.read("../particle/lj.txt");
  Particle particle = particles.particle(0);
  EXPECT_EQ(particle.num_sites(), 1);
  EXPECT_EQ(particles.site_type(0, 0), 0);
  EXPECT_EQ(3, particles.dimension());
  for (int dim = 0; dim < particles.dimension(); ++dim) {
    EXPECT_NEAR(0., particles.site_coord(0, 0, dim), NEAR_ZERO);
  }
  std::vector<Properties> props;
  FileParticle().read_properties("../particle/lj.txt", &particle, NULL, &props);
  EXPECT_NEAR(1., props[0].value("epsilon"), NEAR_ZERO);
  EXPECT_NEAR(1., props[0].value("sigma"), NEAR_ZERO);
  EXPECT_NEAR(3., props[0].value("cutoff"), NEAR_ZERO);
  TRY(
    props[0].value("charge");
    CATCH_PHRASE("not found");
  );
  EXPECT_EQ(0, file.num_bonds());
  EXPECT_EQ(0, file.num_bond_types());
  EXPECT_EQ(0, file.num_angles());
  EXPECT_EQ(0, file.num_angle_types());
  EXPECT_EQ(0, file.num_dihedrals());
  EXPECT_EQ(0, file.num_dihedral_types());
  EXPECT_EQ(0, file.num_impropers());
  EXPECT_EQ(0, file.num_improper_types());
}

TEST(FileParticle, data_spce) {
  for (std::string data : {"../particle/spce.txt",
                           "../plugin/configuration/test/data/spce.txt.new",
                           "../plugin/configuration/test/data/spce.txt.old"}) {
    INFO("data:" << data);
    FileParticle file;
    EXPECT_EQ(3, file.read_section("Sites", data));
    std::vector<std::string> stype;
    EXPECT_EQ(2, file.read_section("Site Types", data, "#", &stype));
    if (data == "../plugin/configuration/test/data/spce.txt.new") {
      EXPECT_EQ(static_cast<int>(stype.size()), 2);
      EXPECT_EQ(stype[0], "O");
      EXPECT_EQ(stype[1], "H");
    }
    const ParticleFactory particles = file.read(data);
    Particle particle = particles.particle(0);
    EXPECT_EQ(particle.num_sites(), 3);
    EXPECT_EQ(particles.site_type(0, 0), 0);
    EXPECT_NEAR(0., particles.site_coord(0, 0, 0), NEAR_ZERO);
    EXPECT_NEAR(0., particles.site_coord(0, 0, 1), NEAR_ZERO);
    EXPECT_NEAR(0., particles.site_coord(0, 0, 2), NEAR_ZERO);
    EXPECT_EQ(particles.site_type(0, 1), 1);
    EXPECT_NEAR(1.0, particles.site_coord(0, 1, 0), NEAR_ZERO);
    EXPECT_NEAR(0., particles.site_coord(0, 1, 1), NEAR_ZERO);
    EXPECT_NEAR(0., particles.site_coord(0, 1, 2), NEAR_ZERO);
    EXPECT_EQ(particles.site_type(0, 2), 1);
    EXPECT_NEAR(-0.333313247568237000, particles.site_coord(0, 2, 0), NEAR_ZERO);
    EXPECT_NEAR(0.942816142731718000, particles.site_coord(0, 2, 1), NEAR_ZERO);
    EXPECT_NEAR(0., particles.site_coord(0, 2, 2), NEAR_ZERO);

    std::vector<Properties> props;
    file.read_properties("../particle/spce.txt", &particle, NULL, &props);
    EXPECT_NEAR(0.650169581, props[0].value("epsilon"), NEAR_ZERO);
    EXPECT_NEAR(3.16555789, props[0].value("sigma"), NEAR_ZERO);
    EXPECT_NEAR(-0.8476, props[0].value("charge"), NEAR_ZERO);
    EXPECT_NEAR(10., props[0].value("cutoff"), NEAR_ZERO);
    EXPECT_NEAR(0, props[1].value("epsilon"), NEAR_ZERO);
    EXPECT_NEAR(0, props[1].value("sigma"), NEAR_ZERO);
    EXPECT_NEAR(0.4238, props[1].value("charge"), NEAR_ZERO);
    EXPECT_NEAR(10., props[1].value("cutoff"), NEAR_ZERO);

    // bonds
    DEBUG("bonds");
    EXPECT_EQ(2, file.num_bonds());
    EXPECT_EQ(1, file.num_bond_types());
    EXPECT_EQ(1, file.num_angles());
    EXPECT_EQ(1, file.num_angle_types());
    EXPECT_EQ(2, particle.num_bonds());
    EXPECT_EQ(1, particle.num_angles());
    TRY(
      particle.bond(0).property("doesnotexist");
      CATCH_PHRASE("not found");
    );
    EXPECT_NEAR(1., particle.bond(0).property("length"), NEAR_ZERO);
    EXPECT_NEAR(0.0001, particle.bond(0).property("delta"), NEAR_ZERO);
    EXPECT_NEAR(109.47, particle.angle(0).property("degrees"), NEAR_ZERO);
    EXPECT_NEAR(0.01, particle.angle(0).property("delta"), NEAR_ZERO);
    if (data == "../particle/data.txt" ||
        data == "../plugin/configuration/test/data/data.txt.old") {
      EXPECT_EQ(particles.site_name(0, 0), "0");
      EXPECT_EQ(particles.site_name(0, 1), "1");
      EXPECT_EQ(particles.site_name(0, 2), "2");
    } else if (data == "../plugin/charge/test/data/data.txt2") {
      EXPECT_EQ(particles.site_name(0, 0), "O1");
      EXPECT_EQ(particles.site_name(0, 1), "H1");
      EXPECT_EQ(particles.site_name(0, 2), "H2");
    }
  }
}

TEST(FileParticle, dimer) {
  FileParticle file;
  const ParticleFactory particles = file.read("../particle/dimer.txt");
  EXPECT_EQ(particles.particle(0).num_sites(), 2);
  EXPECT_EQ(1., particles.site_coord(0, 1, 0));
}

TEST(FileParticle, no_newline_at_eof) {
  FileParticle file;
  Particle particle = file.read(
    "../plugin/configuration/test/data/spherocylinder.txt").particle(0);
  EXPECT_EQ(particle.num_bonds(), 1);
}

TEST(FileParticle, angle_square_well_deprecated) {
  const std::string data =
    "../plugin/configuration/test/data/angle_square_well_deprecated.txt";
  Particle particle = FileParticle().read(data).particle(0);
  FileParticle().read_properties(data, &particle);
  const Angle& angle = particle.angle(0);
  EXPECT_NEAR(60., angle.property("min_degrees"), NEAR_ZERO);
  EXPECT_NEAR(120., angle.property("max_degrees"), NEAR_ZERO);
  EXPECT_FALSE(angle.has_property("minimum"));
  EXPECT_FALSE(angle.has_property("maximum"));
}

}  // namespace feasst
