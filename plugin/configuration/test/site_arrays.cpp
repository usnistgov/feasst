#include <sstream>
#include <vector>
#include "utils/test/utils.h"
#include "math/include/position.h"
#include "configuration/include/domain.h"
#include "configuration/include/group.h"
#include "configuration/include/model_params.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"

namespace feasst {

// Configuration::check requires that the arrays are the same as the particles.
TEST(SiteArrays, each_change) {
  Configuration config({{"cubic_side_length", "8"},
    {"particle_type", "lj:../particle/lj.txt,spce:../particle/spce.txt,"
                      "spce2:../particle/spce.txt"},
    {"add_num_lj_particles", "2"}, {"add_num_spce_particles", "2"}});
  const SiteArrays& arrays = config.particles().site_arrays();
  EXPECT_EQ(std::vector<int>({0, 1, 2, 5}), arrays.first_site);
  EXPECT_EQ(std::vector<int>({0, 0, 1, 2, 2, 1, 2, 2}), arrays.type);
  EXPECT_EQ(8, static_cast<int>(arrays.x.size()));
  config.check();

  // displace a particle, and then one of its sites
  const Select spce(3, config.select_particle(3));
  config.displace_particle(spce, Position({1., 2., 3.}));
  EXPECT_EQ(1., arrays.x[5]);
  EXPECT_EQ(2., arrays.y[5]);
  EXPECT_EQ(3., arrays.z[5]);
  config.check();
  Select site;
  site.add_site(3, 1);
  config.displace(site, Position({0., 0., 0.5}));
  EXPECT_EQ(config.select_particle(3).site(1).position().coord(2), arrays.z[6]);
  config.check();

  // update positions with a selection that is wrapped
  Select moved(spce, config.particles());
  for (int index = 0; index < 3; ++index) {
    moved.set_site_position(0, index, Position({5., 0.1*index, 0.}));
  }
  config.update_positions(moved);
  EXPECT_EQ(-3., arrays.x[5]);
  config.check();

  config.set_selection_physical(site, false);
  EXPECT_EQ(std::vector<char>({1, 1, 1, 1, 1, 1, 0, 1}), arrays.is_physical);
  config.check();
  config.set_selection_physical(site, true);

  config.set_particle_type(2, spce);
  EXPECT_EQ(std::vector<int>({0, 0, 1, 2, 2, 3, 4, 4}), arrays.type);
  config.check();

  config.change_volume(100, argtype());
  EXPECT_NE(-3., arrays.x[5]);
  config.check();
  config.change_volume(-50, {{"dimension", "1"}});
  config.check();

  // ghosts keep their place, and are used again.
  config.remove_particle(Select(0, config.select_particle(0)));
  config.check();
  config.add_particle_of_type(0);
  EXPECT_EQ(8, static_cast<int>(arrays.x.size()));
  config.add_particle_of_type(0);
  EXPECT_EQ(std::vector<int>({0, 1, 2, 5, 8}), arrays.first_site);
  config.check();

  // a copy shares the particles, and thus also the arrays.
  Configuration copy = config;
  copy.displace_particle(Select(1, copy.select_particle(1)),
                         Position({0.5, 0., 0.}));
  EXPECT_EQ(0.5, arrays.x[1]);
  config.check();

  // the arrays are made again when read.
  Configuration config2 = test_serialize(config);
  config2.check();
  EXPECT_EQ(arrays.x, config2.particles().site_arrays().x);
}

TEST(SiteArrays, remove) {
  Configuration config({{"cubic_side_length", "8"},
    {"particle_type", "lj:../particle/lj.txt,spce:../particle/spce.txt"},
    {"add_num_lj_particles", "1"}, {"add_num_spce_particles", "2"}});
  ParticleFactory particles = config.particles();
  particles.remove(0);
  particles.check();
  EXPECT_EQ(std::vector<int>({0, 3}), particles.site_arrays().first_site);
  Group oxygen(argtype({{"site_type", "1"},
                        {"particle_type", "spce"}}));
  oxygen.name_to_index(config.unique_types());
  particles = config.particles();
  particles.remove(oxygen);
  particles.check();
  EXPECT_EQ(std::vector<int>({1, 1}), particles.site_arrays().type);
  config.check();
}

TEST(SiteArrays, two_dimensions) {
  Configuration config({{"side_length", "8,8"},
    {"particle_type", "../particle/atom2d.txt"},
    {"add_num_0_particles", "1"}});
  config.displace_particle(Select(0, config.select_particle(0)),
                           Position(std::vector<double>({1., 2.})));
  const SiteArrays& arrays = config.particles().site_arrays();
  EXPECT_EQ(std::vector<double>({1.}), arrays.x);
  EXPECT_EQ(std::vector<double>({2.}), arrays.y);
  EXPECT_EQ(std::vector<double>({0.}), arrays.z);
  config.check();
}

}  // namespace feasst
