#include <sstream>
#include <vector>
#include "utils/test/utils.h"
#include "utils/include/revision.h"
#include "math/include/position.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/configuration.h"

namespace feasst {

namespace {

Configuration three_lj() {
  Configuration config({{"cubic_side_length", "8"},
    {"particle_type", "lj:../particle/lj.txt,spce:../particle/spce.txt"},
    {"add_num_lj_particles", "3"}});
  config.update_positions({{0., 0., 0.}, {1., 0., 0.}, {0., 2., 0.}});
  return config;
}

Select particle_select(const int index, const Configuration& config) {
  Select select;
  select.add_particle(config.select_particle(index), index);
  return select;
}

// Expect that only the given particle changed since the revision, and that
// it was also remembered by particles_changed_since.
void expect_only_changed(const int index, const std::vector<uint64_t>& before,
    const uint64_t config_before, const Configuration& config) {
  EXPECT_NE(config_before, config.revision());
  for (int part = 0; part < static_cast<int>(before.size()); ++part) {
    if (part == index) {
      EXPECT_NE(before[part], config.particle_revision(part));
    } else {
      EXPECT_EQ(before[part], config.particle_revision(part));
    }
  }
  std::vector<int> changed;
  EXPECT_TRUE(config.particles_changed_since(config_before, &changed));
  ASSERT_GE(static_cast<int>(changed.size()), 1);
  for (const int part : changed) {
    EXPECT_EQ(index, part);
  }
}

}  // namespace

TEST(Configuration, revisions_of_each_change) {
  Configuration config = three_lj();
  ASSERT_EQ(3, config.num_particles());
  ASSERT_EQ(3, static_cast<int>(config.particle_revisions().size()));
  std::vector<int> changed;

  // Reading does not change the revisions.
  std::vector<uint64_t> before = config.particle_revisions();
  uint64_t config_before = config.revision();
  Position position;
  config.select_site_position(1, 0, &position);
  std::vector<int> num;
  config.num_sites_of_type(config.selection_of_all(), &num);
  EXPECT_EQ(before, config.particle_revisions());
  EXPECT_EQ(config_before, config.revision());
  EXPECT_TRUE(config.particles_changed_since(config_before, &changed));
  EXPECT_EQ(0, static_cast<int>(changed.size()));

  // displace
  config.displace_particle(particle_select(1, config), Position({0.1, 0., 0.}));
  expect_only_changed(1, before, config_before, config);

  // replace the position
  before = config.particle_revisions();
  config_before = config.revision();
  Select part(2, config.particles());
  for (int site = 0; site < part.num_sites(0); ++site) {
    part.add_to_site_position(0, site, Position({0., 0.1, 0.}));
  }
  config.update_positions(part, true);
  expect_only_changed(2, before, config_before, config);

  // update the positions of a selection
  before = config.particle_revisions();
  config_before = config.revision();
  Select select(particle_select(0, config), config.particles());
  select.set_site_position(0, 0, Position({0.2, 0.2, 0.2}));
  config.update_positions(select);
  expect_only_changed(0, before, config_before, config);

  // physical
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_selection_physical(particle_select(2, config), false);
  expect_only_changed(2, before, config_before, config);
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_selection_physical(particle_select(2, config), true);
  expect_only_changed(2, before, config_before, config);

  // properties
  before = config.particle_revisions();
  config_before = config.revision();
  config.add_or_set_site_property("test", 1., 1, 0);
  expect_only_changed(1, before, config_before, config);
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_site_property("test", 2., 1, 0);
  expect_only_changed(1, before, config_before, config);

  // remove, then add with a ghost
  before = config.particle_revisions();
  config_before = config.revision();
  EXPECT_FALSE(config.is_ghost(1));
  config.remove_particle(particle_select(1, config));
  EXPECT_TRUE(config.is_ghost(1));
  expect_only_changed(1, before, config_before, config);
  before = config.particle_revisions();
  config_before = config.revision();
  config.add_particle_of_type(0);
  EXPECT_FALSE(config.is_ghost(1));
  EXPECT_EQ(3, config.num_particles());
  expect_only_changed(1, before, config_before, config);

  // remove, then revive
  config.remove_particle(particle_select(0, config));
  before = config.particle_revisions();
  config_before = config.revision();
  Select ghost;
  ghost.add_particle(config.select_particle(0), 0);
  config.revive(ghost);
  EXPECT_FALSE(config.is_ghost(0));
  expect_only_changed(0, before, config_before, config);

  // a new particle
  config_before = config.revision();
  config.add_particle_of_type(0);
  EXPECT_EQ(4, static_cast<int>(config.particle_revisions().size()));
  EXPECT_FALSE(config.is_ghost(3));
  EXPECT_TRUE(config.particles_changed_since(config_before, &changed));
  EXPECT_EQ(std::vector<int>({3}), changed);

  // the type of the sites and particles
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_site_type(0, 0, 0);
  for (int index = 0; index < 4; ++index) {
    EXPECT_NE(before[index], config.particle_revision(index));
  }
  EXPECT_TRUE(config.particles_changed_since(config_before, &changed));
  EXPECT_EQ(std::vector<int>({0, 1, 2, 3}), changed);
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_particle_type(0, particle_select(2, config));
  expect_only_changed(2, before, config_before, config);

  // A change of volume changes all, and is not remembered as indices.
  before = config.particle_revisions();
  config_before = config.revision();
  config.change_volume(10., {{"dimension", "-1"}});
  for (int index = 0; index < 4; ++index) {
    EXPECT_NE(before[index], config.particle_revision(index));
  }
  EXPECT_FALSE(config.particles_changed_since(config_before, &changed));

  // A change of the side lengths does not change the particles.
  before = config.particle_revisions();
  config_before = config.revision();
  config.set_side_lengths(Position({9., 9., 9.}));
  EXPECT_EQ(before, config.particle_revisions());
  EXPECT_EQ(config_before, config.revision());
}

TEST(Configuration, revisions_remembered) {
  Configuration config = three_lj();
  std::vector<int> changed;
  const uint64_t start = config.revision();
  // Consecutive changes of the same particle in different calls are each
  // remembered, because the revision between them may have been seen.
  std::vector<uint64_t> seen;
  for (int i = 0; i < 3; ++i) {
    config.displace_particle(particle_select(2, config),
                             Position({0.01, 0., 0.}));
    seen.push_back(config.revision());
  }
  config.displace_particle(particle_select(0, config),
                           Position({0.01, 0., 0.}));
  config.displace_particle(particle_select(2, config),
                           Position({0.01, 0., 0.}));
  EXPECT_TRUE(config.particles_changed_since(start, &changed));
  EXPECT_EQ(std::vector<int>({2, 2, 2, 0, 2}), changed);
  EXPECT_TRUE(config.particles_changed_since(seen[0], &changed));
  EXPECT_EQ(std::vector<int>({2, 2, 0, 2}), changed);
  EXPECT_TRUE(config.particles_changed_since(seen[2], &changed));
  EXPECT_EQ(std::vector<int>({0, 2}), changed);

  // The changes of the sites of a particle in one call are combined.
  config.add_particle_of_type(1);
  ASSERT_EQ(3, config.select_particle(3).num_sites());
  const uint64_t before_spce = config.revision();
  Select spce(particle_select(3, config), config.particles());
  for (int site = 0; site < 3; ++site) {
    spce.set_site_position(0, site, Position({1., 1., 1. + 0.1*site}));
  }
  config.update_positions(spce);
  EXPECT_TRUE(config.particles_changed_since(before_spce, &changed));
  EXPECT_EQ(std::vector<int>({3}), changed);
  config.remove_particle(particle_select(3, config));

  // A revision that is not of this Configuration is not found.
  EXPECT_FALSE(config.particles_changed_since(new_revision(), &changed));

  // Too many changes are not remembered.
  for (int i = 0; i < 100; ++i) {
    config.displace_particle(particle_select(i % 2, config),
                             Position({0.001, 0., 0.}));
  }
  EXPECT_FALSE(config.particles_changed_since(start, &changed));

  // A copy has the same revisions until either changes, and then the
  // revision of one is not found in the other.
  Configuration copy = config;
  EXPECT_EQ(config.revision(), copy.revision());
  EXPECT_EQ(config.particle_revisions(), copy.particle_revisions());
  const uint64_t shared = config.revision();
  copy.displace_particle(particle_select(1, copy), Position({0.1, 0., 0.}));
  config.displace_particle(particle_select(0, config), Position({0.1, 0., 0.}));
  EXPECT_NE(config.revision(), copy.revision());
  EXPECT_NE(config.particle_revision(1), copy.particle_revision(1));
  EXPECT_NE(config.particle_revision(0), copy.particle_revision(0));
  EXPECT_EQ(config.particle_revision(2), copy.particle_revision(2));
  EXPECT_TRUE(copy.particles_changed_since(shared, &changed));
  EXPECT_EQ(std::vector<int>({1}), changed);
  EXPECT_FALSE(copy.particles_changed_since(config.revision(), &changed));

  // A Configuration that is read has new revisions.
  std::stringstream ss;
  config.serialize(ss);
  Configuration config2(ss);
  EXPECT_EQ(4, static_cast<int>(config2.particle_revisions().size()));
  for (int index = 0; index < 4; ++index) {
    EXPECT_NE(config.particle_revision(index),
              config2.particle_revision(index));
    EXPECT_EQ(index == 3, config2.is_ghost(index));
  }
  EXPECT_FALSE(config2.particles_changed_since(config.revision(), &changed));
}

TEST(Configuration, revision_of_ghosts_when_read) {
  Configuration config = three_lj();
  config.remove_particle(particle_select(1, config));
  std::stringstream ss;
  config.serialize(ss);
  Configuration config2(ss);
  EXPECT_FALSE(config2.is_ghost(0));
  EXPECT_TRUE(config2.is_ghost(1));
  EXPECT_FALSE(config2.is_ghost(2));
}

TEST(ModelParams, revision) {
  Configuration config = three_lj();
  const ModelParams& params = config.model_params();
  uint64_t before = params.revision();
  params.select("epsilon").mixed_values();
  params.properties();
  EXPECT_EQ(before, params.revision());

  config.set_model_param("epsilon", 0, 2.);
  EXPECT_NE(before, params.revision());
  before = params.revision();
  config.set_model_param("sigma", 0, 1, 1.5);
  EXPECT_NE(before, params.revision());
  before = params.revision();
  config.add_or_set_model_param("alpha", 0.3);
  EXPECT_NE(before, params.revision());
  before = params.revision();
  config.add_or_set_model_param("alpha", 0.4);
  EXPECT_NE(before, params.revision());
  before = params.revision();
  config.get_model_params()->set_physical_constants(MakeCODATA2014());
  EXPECT_NE(before, params.revision());

  // A ModelParam that is changed directly also changes the revision.
  ModelParam param;
  before = param.revision();
  param.add(1.);
  EXPECT_NE(before, param.revision());
  before = param.revision();
  param.mix();
  EXPECT_NE(before, param.revision());
  before = param.revision();
  param.set(0, 2.);
  EXPECT_NE(before, param.revision());
  before = param.revision();
  param.set_mixed(0, 0, 3.);
  EXPECT_NE(before, param.revision());
}

}  // namespace feasst
