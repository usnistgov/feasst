#include <fstream>
#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "configuration/test/config_utils.h"
#include "configuration/include/file_xyz.h"
#include "configuration/include/domain.h"
#include "configuration/include/select.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "math/include/utils_math.h"
#include "utils/include/debug.h"

namespace feasst {

TEST(Configuration, type_to_file_name) {
  for (const std::string spce : {
      "../plugin/configuration/test/data/spce.txt.new",
      "../plugin/configuration/test/data/spce.txt.old"}) {
    INFO(spce);
    Configuration config({{"particle_type", "../particle/atom.txt,../particle/lj.txt,../particle/"+spce+",../particle/lj.txt"}});
    //Configuration config(argtype({{"particle_type", "../particle/atom.txt,../particle/lj.txt,../particle/"+spce+",../particle/lj.txt"}}));
    //std::stringstream ss;
    //config.serialize(ss);
    //INFO(ss.str());
  //  TRY(
  //    auto config2 = config;
  //    config2.add_particle_type("../particle/atom.txt");
  //    CATCH_PHRASE("already provided");
  //  );
    EXPECT_EQ(4, config.num_particle_types());
    EXPECT_EQ("../particle/atom.txt", config.type_to_file_name(0));
    EXPECT_EQ("../particle/lj.txt", config.type_to_file_name(1));
    EXPECT_EQ("../particle/" + spce, config.type_to_file_name(2));

    config.add_particle_type("../particle/lj.txt");
    EXPECT_EQ(5, config.num_particle_types());
    EXPECT_EQ("../particle/lj.txt", config.type_to_file_name(4));
    EXPECT_EQ("4", config.particle_type_to_name(4));

    // lj.txt is loaded three times but has one site type, LJ.
    EXPECT_EQ(4, config.num_site_types());
    const std::vector<std::vector<int> > nstppt =
      config.num_site_types_per_particle_type();
    EXPECT_EQ(5, static_cast<int>(nstppt.size()));
    EXPECT_EQ(std::vector<int>({1, 0, 0, 0}), nstppt[0]);
    EXPECT_EQ(std::vector<int>({0, 1, 0, 0}), nstppt[1]);
    EXPECT_EQ(std::vector<int>({0, 0, 1, 2}), nstppt[2]);
    EXPECT_EQ(std::vector<int>({0, 1, 0, 0}), nstppt[3]);
    EXPECT_EQ(std::vector<int>({0, 1, 0, 0}), nstppt[4]);
    EXPECT_EQ(0, config.unique_type(3).num_sites());
    EXPECT_EQ(1, config.particle_types().site_type(4, 0));

    EXPECT_NEAR(config.unique_types().site_arrays().x[3], 1., NEAR_ZERO);
    EXPECT_EQ("A", config.site_type_to_name(0));
    EXPECT_EQ("LJ", config.site_type_to_name(1));
    EXPECT_EQ("LJ1", config.site_index_to_name(1, 0));
    EXPECT_EQ(config.particle_types().site_name(0, 0), "A1");
    EXPECT_EQ(config.unique_types().site_name(0, 0), "A");
    EXPECT_EQ(config.particle_types().site_name(1, 0), "LJ1");
    EXPECT_EQ(config.unique_types().site_name(1, 0), "LJ");
    EXPECT_EQ(config.particle_types().site_name(3, 0), "LJ1");
    EXPECT_EQ(config.particle_types().site_name(4, 0), "LJ1");
    EXPECT_EQ(config.site_name_to_index(4, "LJ1"), 0);
    EXPECT_EQ(config.site_name_to_index(-1, "LJ1"), 0);
    EXPECT_EQ(config.site_type_name_to_index("LJ"), 1);
    if (spce == "../plugin/configuration/test/data/spce.txt.old") {
      EXPECT_EQ("0", config.site_type_to_name(2));
      EXPECT_EQ("1", config.site_type_to_name(3));
      EXPECT_EQ(config.particle_types().site_name(2, 0), "0");
      EXPECT_EQ(config.particle_types().site_name(2, 1), "1");
      EXPECT_EQ(config.particle_types().site_name(2, 2), "2");
      EXPECT_EQ(config.unique_types().site_name(2, 0), "0");
      EXPECT_EQ(config.unique_types().site_name(2, 1), "1");
      EXPECT_EQ(config.particle_type(2).bond(0).name(), "0");
      EXPECT_EQ(config.particle_type(2).bond(1).name(), "1");
      EXPECT_EQ(config.unique_type(2).bond(0).name(), "0");
      EXPECT_EQ(config.particle_type(2).angle(0).name(), "0");
      EXPECT_EQ(config.unique_type(2).angle(0).name(), "0");
    } else if (spce ==  "../plugin/configuration/test/data/spce.txt.new") {
      EXPECT_EQ("O", config.site_type_to_name(2));
      EXPECT_EQ("H", config.site_type_to_name(3));
      EXPECT_EQ("H2", config.site_index_to_name(2, 2));
      EXPECT_EQ(config.particle_types().site_name(2, 0), "O1");
      EXPECT_EQ(config.site_name_to_index(2, "O1"), 0);
      TRY(
        config.site_name_to_index(2, "OX1");
        CATCH_PHRASE("Could not find");
      );
      TRY(
        config.site_name_to_index(1, "O1");
        CATCH_PHRASE("Could not find");
      );
      EXPECT_EQ(config.particle_types().site_name(2, 1), "H1");
      EXPECT_EQ(config.site_name_to_index(2, "H1"), 1);
      EXPECT_EQ(config.particle_types().site_name(2, 2), "H2");
      EXPECT_EQ(config.site_name_to_index(2, "H2"), 2);
      EXPECT_EQ(config.unique_types().site_name(2, 0), "O");
      EXPECT_EQ(config.site_type_name_to_index("O"), 2);
      EXPECT_EQ(config.unique_types().site_name(2, 1), "H");
      EXPECT_EQ(config.site_type_name_to_index("H"), 3);
      EXPECT_EQ(config.unique_types().site_name(2, 1), "H");
      EXPECT_EQ(config.particle_type(2).bond(0).name(), "O1H1");
      EXPECT_EQ(config.particle_type(2).bond(1).name(), "O1H2");
      EXPECT_EQ(config.unique_type(2).bond(0).name(), "OH");
      EXPECT_EQ(config.particle_type(2).angle(0).name(), "H1O1H2");
      EXPECT_EQ(config.unique_type(2).angle(0).name(), "HOH");
    }
  }
}

// spce, lj and atom.txt once had numbers for names, and others named *_new.txt.
TEST(Configuration, deprecated_site_index) {
  std::ofstream("tmp/spce_params.txt") << "epsilon 0 0.25\n";
  Configuration config({{"cubic_side_length", "20"},
    {"particle_type", "water:../particle/spce_new.txt"},
    {"sigma0", "3"}, {"cutoff0_1", "7"}, {"group", "oxygen"},
    {"oxygen_site_type", "0"}, {"add_num_water_particles", "1"},
    {"model_param_file", "tmp/spce_params.txt"}});
  EXPECT_EQ("../particle/spce.txt", config.type_to_file_name(0));
  EXPECT_EQ(1, config.group_select(1).num_sites());
  EXPECT_EQ(1, config.site_type_name_to_index("1"));
  EXPECT_EQ(2, config.site_name_to_index(0, "2"));
  EXPECT_EQ(0, config.site_name_to_index(0, ""));
  EXPECT_EQ(3, config.model_params().select("sigma").value(0));
  EXPECT_EQ(0.25, config.model_params().select("epsilon").value(0));
  EXPECT_EQ(7, config.model_params().select("cutoff").mixed_value(0, 1));
  TRY(
    config.site_type_name_to_index("2");
    CATCH_PHRASE("Could not find a site_type_name:2");
  );
  // ambiguous with more than one particle type
  Configuration two(argtype({{"particle_type",
    "../particle/lj.txt,../particle/spce.txt"}}));
  TRY(
    two.site_type_name_to_index("0");
    CATCH_PHRASE("Could not find a site_type_name:0");
  );
  TRY(
    Configuration({{"particle_type", "../particle/lj.txt,../particle/lj.txt"},
                   {"sigma1", "2"}});
    CATCH_PHRASE("unused argument");
  );
}

TEST(Configuration, shared_site_types) {
  // The same site type name in another file with the same properties is shared.
  Configuration config(argtype({{"particle_type",
    "lj:../particle/lj.txt,spce:../particle/spce.txt,lj2:../particle/lj.txt"}}));
  EXPECT_EQ(3, config.num_site_types());
  EXPECT_EQ(1, config.particle_types().site_type(1, 0));
  EXPECT_EQ(0, config.particle_types().site_type(2, 0));
  EXPECT_EQ(0, config.unique_type(2).num_sites());

  // Different properties are an error.
  std::ofstream("tmp/lj_eps2.txt") <<
    "Site Types\n\nLJ sigma=1 epsilon=2 cutoff=3\n\n"
    "Sites\n\nLJ1 LJ 0 0 0\n";
  TRY(
    Configuration(argtype({{"particle_type",
      "a:../particle/lj.txt,b:tmp/lj_eps2.txt"}}));
    CATCH_PHRASE("epsilon:1(existing)!=2");
  );

  // Unless the second is distinct.
  Configuration distinct({{"particle_type",
    "a:../particle/lj.txt,b:tmp/lj_eps2.txt,c:../particle/lj.txt"},
    {"distinct_site_types", "b,c"}, {"sigmaLJ@c", "1.5"}});
  EXPECT_EQ(3, distinct.num_site_types());
  EXPECT_EQ("LJ@b", distinct.site_type_to_name(1));
  EXPECT_EQ(2, distinct.site_type_name_to_index("LJ@c"));
  EXPECT_EQ(2, distinct.model_params().select("epsilon").value(1));
  EXPECT_EQ(1.5, distinct.model_params().select("sigma").value(2));
  EXPECT_EQ(1, distinct.model_params().select("sigma").value(0));
  TRY(
    Configuration({{"particle_type", "a:../particle/lj.txt"},
                   {"distinct_site_types", "b"}});
    CATCH_PHRASE("distinct_site_types:b is not a particle type name");
  );

  // A distinct name may not already exist.
  std::ofstream("tmp/lj_at.txt") <<
    "Site Types\n\nLJ@b sigma=1 epsilon=1 cutoff=3\n\n"
    "Sites\n\nLJ1 LJ@b 0 0 0\n";
  TRY(
    Configuration({{"particle_type", "a:tmp/lj_at.txt,b:../particle/lj.txt"},
                   {"distinct_site_types", "b"}});
    CATCH_PHRASE("already exists");
  );

  // Numeric names are not shared, even with the same properties (deprecated).
  std::ofstream("tmp/numeric3.txt") << "Site Types\n\n"
    "0 sigma=1 epsilon=1 cutoff=3\n1 sigma=1 epsilon=1 cutoff=3\n"
    "2 sigma=0 epsilon=0 cutoff=0\n\nSites\n\n0 0 0 0 0\n1 1 1 0 0\n"
    "2 2 2 0 0\n";
  std::ofstream("tmp/numeric2.txt") << "Site Types\n\n"
    "0 sigma=1 epsilon=1 cutoff=3\n1 sigma=0 epsilon=0 cutoff=0\n\n"
    "Sites\n\n0 0 0 0 0\n1 1 1 0 0\n";
  Configuration numeric(argtype({{"particle_type", "a:tmp/numeric3.txt,"
    "b:tmp/numeric2.txt,c:tmp/numeric2.txt,d:tmp/numeric2.txt"}}));
  EXPECT_EQ(9, numeric.num_site_types());
  EXPECT_EQ("0@b", numeric.site_type_to_name(3));
  EXPECT_EQ("1@b", numeric.site_type_to_name(4));
  EXPECT_EQ("0@c", numeric.site_type_to_name(5));
  EXPECT_EQ("0@d", numeric.site_type_to_name(7));
  EXPECT_EQ(0, numeric.model_params().select("sigma").value(4));
  EXPECT_EQ(5, numeric.particle_types().site_type(2, 0));
  EXPECT_EQ(7, numeric.particle_types().site_type(3, 0));

  // Site names are local to the particle type.
  EXPECT_EQ(0, config.site_name_to_index(2, "LJ1"));
  EXPECT_EQ(2, config.site_name_to_index(1, "H2"));
  TRY(
    config.site_name_to_index(2, "H2");
    CATCH_PHRASE("Could not find a site:H2");
  );
  EXPECT_EQ(2, config.site_name_to_index(-1, "H2"));
}

TEST(Configuration, coordinates_and_wrapping) {
  auto config = MakeConfiguration({{"cubic_side_length", "5"},
    {"particle_type", "atom:../particle/atom.txt"},
    {"add_num_atom_particles", "2"}});
  Position pos;
  pos.set_to_origin_3D();
  pos.set_coord(0, -583);
  pos.set_coord(1, 83.34);
  pos.set_coord(2, 0.005783);
  Select select(0, config->particles());
  //select.particle(0, config);
  config->displace_particles(select, pos);
  config->wrap_particle(0);
  EXPECT_EQ(config->num_particles(), 2);
  EXPECT_EQ(config->dimension(), 3);

  Configuration config2 = test_serialize(*config);

  { Position site_position;
    config2.select_site_position(0, 0, &site_position);
    EXPECT_NEAR(2.,       site_position.coord(0), 10*NEAR_ZERO);
    EXPECT_NEAR(-1.66,    site_position.coord(1), 10*NEAR_ZERO);
    EXPECT_NEAR(0.005783, site_position.coord(2), 10*NEAR_ZERO);
  }

  // test unwrapped
  config2.init_wrap(false);
  config2.displace_particles(select, pos);
  config2.wrap_particle(0);
  Configuration config3 = test_serialize(config2);
  { Position site_position;
    config3.select_site_position(0, 0, &site_position);
    EXPECT_NEAR(2 - 583,       site_position.coord(0), 10*NEAR_ZERO);
    EXPECT_NEAR(-1.66 + 83.34,    site_position.coord(1), 10*NEAR_ZERO);
    EXPECT_NEAR(0.005783 + 0.005783, site_position.coord(2), 10*NEAR_ZERO);
  }
}

TEST(Configuration, particle_types_lj) {
  auto config = MakeConfiguration({{"particle_type", "lj:../particle/lj.txt"}});
  config->check();
  EXPECT_EQ(1, config->particle_types().num());
  EXPECT_EQ(1, config->particle_types().num());
  EXPECT_EQ(1, config->particle_types().num_site_types());
  EXPECT_EQ(1, config->particle_types().num_sites());
  EXPECT_EQ(1, config->particle_type(0).num_sites());
  EXPECT_EQ(0, config->particle_types().site_type(0, 0));
  EXPECT_EQ(1, config->unique_types().num_site_types());
  EXPECT_EQ(1, config->unique_types().num_sites());
  EXPECT_EQ(0, config->unique_types().site_type(0, 0));
  EXPECT_EQ(3., config->site_type_properties(0).value("cutoff"));
  EXPECT_EQ(1., config->site_type_properties(0).value("epsilon"));
  EXPECT_EQ(1., config->site_type_properties(0).value("sigma"));
  EXPECT_EQ(1, config->max_sites_in_any_particle());
}

TEST(Configuration, particle_types_spce) {
  auto config = MakeConfiguration({{"particle_type", "spce:../particle/spce.txt"}});
  config->check();
  EXPECT_EQ(2, config->particle_types().num_site_types());
  EXPECT_EQ(3, config->particle_types().num_sites());
  EXPECT_EQ(1, config->particle_types().num());
  EXPECT_EQ(3, config->particle_type(0).num_sites());
  EXPECT_EQ(0, config->particle_types().site_type(0, 0));
  EXPECT_EQ(1, config->particle_types().site_type(0, 1));
  EXPECT_EQ(1, config->particle_types().site_type(0, 2));
  EXPECT_EQ(2, config->unique_types().num_site_types());
  EXPECT_EQ(2, config->unique_types().num_sites());
  EXPECT_EQ(0, config->unique_types().site_type(0, 0));
  EXPECT_EQ(1, config->unique_types().site_type(0, 1));
  EXPECT_EQ(10., config->site_type_properties(0).value("cutoff"));
  EXPECT_EQ(0.650169581, config->site_type_properties(0).value("epsilon"));
  EXPECT_EQ(3.16555789, config->site_type_properties(0).value("sigma"));
  EXPECT_EQ(-0.8476, config->site_type_properties(0).value("charge"));
  EXPECT_EQ(10., config->site_type_properties(1).value("cutoff"));
  EXPECT_EQ(0., config->site_type_properties(1).value("epsilon"));
  EXPECT_EQ(0, config->site_type_properties(1).value("sigma"));
  EXPECT_EQ(0.4238, config->site_type_properties(1).value("charge"));
  EXPECT_EQ(3, config->max_sites_in_any_particle());
}

TEST(Configuration, bonds_spce) {
  Configuration config = spce_sample1();
  EXPECT_EQ(2, config.particle_type(0).num_bonds());
  EXPECT_EQ(1, config.unique_type(0).num_bonds());
  EXPECT_EQ(1., config.unique_type(0).bond(0).property("length"));
  EXPECT_EQ(0.0001, config.unique_type(0).bond(0).property("delta"));
  EXPECT_EQ(2, config.particle_type(0).bond(0).num_sites());
  EXPECT_EQ(0, config.particle_type(0).bond(0).site(0));
  EXPECT_EQ(1, config.particle_type(0).bond(0).site(1));
  EXPECT_EQ(2, config.particle_type(0).bond(1).num_sites());
  EXPECT_EQ(0, config.particle_type(0).bond(1).site(0));
  EXPECT_EQ(2, config.particle_type(0).bond(1).site(1));

  // add an actual particle and see if it has more info than necessary
  config.add_particle_of_type(0);
  EXPECT_EQ(0, config.particle(0).num_bonds());
}

TEST(Configuration, order) {
  auto config = MakeConfiguration({{"cubic_side_length", "7"},
                                   {"particle_type", "spce:../particle/spce.txt"}});
  config->add_particle_of_type(0);
  TRY(
    config->add_particle_type("../particle/lj.txt");
    CATCH_PHRASE("types cannot be added after particles");
  );
}

TEST(Configuration, group) {
  auto config = MakeConfiguration({{"cubic_side_length", "7"}});
  TRY(
    Configuration config_err(*config);
    config_err.add(MakeGroup({{"site_type", "0"}}));
    CATCH_PHRASE("add groups after particle types");
  );
  config->add_particle_type("../particle/spce.txt", "spce");
  TRY(
    Configuration config_err(*config);
    config_err.add(MakeGroup({{"site_type", "Hello"}}));
    CATCH_PHRASE("Could not find a site_type_name:Hello");
  );
  config->add_particle_type("../particle/lj.txt", "lj");
  config->add(MakeGroup({{"site_type", "O"}, {"particle_type", "spce"}}), "O");
  config->add(MakeGroup({{"site_type", "LJ"}, {"particle_type", "lj"}}), "LJ");
  config->add(MakeGroup({{"site_type", "H"}, {"particle_type", "spce"}}), "H");
  //config->add(MakeGroup({{"site_type", "2"}, {"particle_type", "1"}}), "none");
  EXPECT_TRUE(config->group_select(0).group().has_property("0"));
  EXPECT_TRUE(config->group_select(1).group().has_property("O"));
  EXPECT_TRUE(config->group_select(2).group().has_property("LJ"));
  EXPECT_TRUE(config->group_select(3).group().has_property("H"));
  //EXPECT_TRUE(config->group_select(3).group().has_property("none"));
  EXPECT_EQ(4, config->group_selects().size());
  for (int part = 0; part < 100; ++part) {
    config->add_particle_of_type(0);
  }
  FileXYZ().load(
    "../plugin/configuration/test/data/spce_sample_config_periodic1.xyz",
    config.get());
  config->add_particle_of_type(1);
  EXPECT_EQ(2, config->num_particle_types());
  EXPECT_EQ(3, config->num_site_types());
  const Select& sel0 = config->group_select(1);
  EXPECT_EQ(100, sel0.num_particles());
  EXPECT_EQ(100, sel0.num_sites());
  for (int index = 0; index < sel0.num_particles(); ++index) {
    EXPECT_EQ(1, sel0.site_indices(index).size());
  }
  const Select& sel1 = config->group_select(2);
  EXPECT_EQ(1, sel1.num_particles());
  EXPECT_EQ(1, sel1.num_sites());
  const Select& sel2 = config->group_select(3);
  EXPECT_EQ(100, sel2.num_particles());
  EXPECT_EQ(200, sel2.num_sites());

//  TrialSelectParticle tselect;
//  tselect.random_particle(config, 1);
//  EXPECT_EQ(1, tselect.mobile().num_particles());
//  EXPECT_EQ(1, tselect.mobile().num_sites());
//  EXPECT_EQ(0, tselect.mobile().site_index(0, 0));
//  EXPECT_GT(100, tselect.mobile().particle_index(0));
//  tselect.random_particle(config, 2);
//  EXPECT_EQ(0, tselect.mobile().num_particles());
//  EXPECT_EQ(0, tselect.mobile().num_sites());
//  tselect.random_particle(config, 3);
//  EXPECT_EQ(1, tselect.mobile().num_particles());
//  EXPECT_EQ(1, tselect.mobile().num_sites());
//  EXPECT_EQ(100, tselect.mobile().particle_index(0));
//
  EXPECT_EQ(301, config->num_sites());
//  config->remove_particles(select);
//  EXPECT_EQ(300, config->num_sites());
}

TEST(Configuration, group_as_arg) {
  auto config = MakeConfiguration({
    {"xyz_file", "../plugin/configuration/test/data/lj_sample_config_periodic4.xyz"},
    {"particle_type", "lj:../particle/lj.txt"},
    {"group", "first"}, {"first_particle_type", "lj"}});
  EXPECT_EQ(2, config->num_groups());
}

TEST(Configuration, select_particle_by_group) {
  Configuration config = spce_sample1();
  config.add(MakeGroup({{"site_type", "O"}}));
  Particle part = config.particle(2, 1);
  EXPECT_EQ(1, part.num_sites());
}

TEST(Configuration, physical_constants) {
  auto config = MakeConfiguration({{"physical_constants", "CODATA2010"}});
  EXPECT_EQ(config->model_params().physical_constants().boltzmann_constant(),
            1.3806488E-23);
  auto config2 = MakeConfiguration();
  EXPECT_EQ(config2->model_params().physical_constants().boltzmann_constant(),
            1.380649E-23);
  TRY(
    auto config3 = MakeConfiguration({{"physical_constants", "bananas"}});
    CATCH_PHRASE("The class name \"bananas\" is not recognized");
  );
}

TEST(Configuration, set_type_type) {
  Configuration config = spce_sample1();
  config.add_particle_of_type(0);
  config.add_particle_of_type(0);
  EXPECT_EQ(1, config.particle_types().site_type(0, 1));
  EXPECT_EQ(1, config.site_type(0, 1));
  EXPECT_EQ(1, config.site_type(1, 1));
  EXPECT_EQ(2, config.particles().num_sites_of_type(1, 1));
  config.set_site_type(0, 1, 0);
  EXPECT_EQ(0, config.particle_types().site_type(0, 1));
  EXPECT_EQ(0, config.site_type(0, 1));
  EXPECT_EQ(0, config.site_type(1, 1));
  EXPECT_EQ(1, config.particles().num_sites_of_type(1, 1));
}

TEST(Configuration, copy_particles) {
  Configuration config1, config2 = spce_sample1();
  EXPECT_EQ(0, config1.num_particles());
  TRY(
    config1.copy_particles(config2);
    CATCH_PHRASE("does not match");
  );
  config1.copy_particles(config2, true);
  EXPECT_EQ(100, config1.num_particles());
  EXPECT_NEAR(config1.site_coord(99, 1, 1),
    6.158403915960, NEAR_ZERO);
}

TEST(Configuration, change_volume) {
  auto config = MakeConfiguration({{"cubic_side_length", "10"},
    {"particle_type", "../particle/spce.txt"}});
  config->add_particle_of_type(0);
  config->add_particle_of_type(0);
  Select second;
  second.add_particle(config->particle(1), 1);
  config->displace_particle(second, Position({1, 1, 1}));
  EXPECT_NEAR(config->site_coord(0, 0, 0), 0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 1, 0), 1.0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 0), -0.333313247568237, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 1), 0.942816142731718, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 0, 0), 1, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 1, 0), 2.0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 0), 0.666686752431763, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 1), 1.942816142731718, NEAR_ZERO);
  EXPECT_EQ(config->domain().volume(), 1000);
  EXPECT_EQ(config->domain().side_length(0), 10);
  EXPECT_EQ(config->domain().side_length(1), 10);
  EXPECT_EQ(config->domain().side_length(2), 10);
  config->change_volume(-10, {{"dimension", "0"}});
  EXPECT_EQ(config->domain().volume(), 990);
  EXPECT_EQ(config->domain().side_length(0), 9.9);
  EXPECT_EQ(config->domain().side_length(1), 10);
  EXPECT_EQ(config->domain().side_length(2), 10);
  EXPECT_NEAR(config->site_coord(0, 0, 0), 0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 1, 0), 1.0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 0), -0.333313247568237, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 1), 0.942816142731718, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 0, 0), 0.99, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 1, 0), 1.99, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 0), 0.656686752431763, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 1), 1.942816142731718, NEAR_ZERO);
  config->change_volume(-10, {{"dimension", "-1"}});
  EXPECT_NEAR(config->domain().volume(), 980, 1e-12);
  EXPECT_NEAR(config->domain().side_length(0), 9.86655379913093, 1e-12);
  EXPECT_NEAR(config->domain().side_length(1), 9.96621595871811, 1e-12);
  EXPECT_NEAR(config->domain().side_length(2), 9.96621595871811, 1e-12);
  EXPECT_NEAR(config->site_coord(0, 0, 0), 0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 1, 0), 1.0, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 0), -0.333313247568237, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(0, 2, 1), 0.942816142731718, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 0, 0), 0.986655379913093, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 1, 0), 1.986655379913093, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 0), 0.653342132344856, NEAR_ZERO);
  EXPECT_NEAR(config->site_coord(1, 2, 1), 1.93943773860353, 2e-15);
}

TEST(Configuration, add_particles_of_type) {
  auto config = MakeConfiguration({{"particle_type", "lj:../particle/lj.txt,atom:../particle/atom.txt"},
    {"add_num_atom_particles", "2"}});
  EXPECT_EQ(2, config->num_particles());
  EXPECT_EQ(1, config->particle(0).type());
  EXPECT_EQ(1, config->particle(1).type());
}

TEST(Configuration, dihedrals) {
  auto config = MakeConfiguration({{"particle_type", "alkane:../particle/n-decane.txt"}, {"add_num_alkane_particles", "1"}});
  EXPECT_EQ(1, config->num_particles());
  EXPECT_EQ(7, config->particle_type(0).num_dihedrals());
  EXPECT_EQ(1, config->unique_type(0).num_dihedrals());
  EXPECT_EQ(0, config->particle(0).num_dihedrals());
  EXPECT_EQ("DihedralTraPPE", config->unique_type(0).dihedral(0).model());
  EXPECT_EQ(8, config->particle_type(0).num_angles());
  EXPECT_EQ(1, config->unique_type(0).num_angles());
  EXPECT_EQ(0, config->particle(0).num_angles());
  EXPECT_EQ("AngleHarmonic", config->unique_type(0).angle(0).model());
  EXPECT_EQ(9, config->particle_type(0).num_bonds());
  EXPECT_EQ(1, config->unique_type(0).num_bonds());
  EXPECT_EQ(0, config->particle(0).num_bonds());
  EXPECT_EQ("RigidBond", config->unique_type(0).bond(0).model());
  EXPECT_EQ(9, config->particle_type(0).num_bonds());
}

TEST(Configuration, set_param) {
  auto config = MakeConfiguration({{"particle_type", "spce:../particle/spce.txt"},
    {"sigmaH", "0.1"},
    {"epsilonO", "5.2"},
    {"cutoff", "2.3"},
    {"cutoffO", "12.3"},
    {"chargeH", "3.3"},
    {"chargeH_H", "-7.3"},
    });
  EXPECT_DOUBLE_EQ(config->model_params().select("sigma").value(1), 0.1);
  EXPECT_DOUBLE_EQ(config->model_params().select("epsilon").value(0), 5.2);
  EXPECT_DOUBLE_EQ(config->model_params().select("cutoff").value(0), 12.3);
  EXPECT_DOUBLE_EQ(config->model_params().select("cutoff").value(1), 2.3);
  EXPECT_DOUBLE_EQ(config->model_params().select("charge").value(0), -0.8476);
  EXPECT_DOUBLE_EQ(config->model_params().select("charge").value(1), 3.3);
  EXPECT_DOUBLE_EQ(config->model_params().select("charge").mixed_values()[1][1], -7.3);
}

TEST(Configuration, particle_with_different_params) {
  auto config = MakeConfiguration({{"particle_type", "lj:../particle/lj.txt,atom:../particle/atom.txt,spce:../particle/spce.txt"}});
  EXPECT_EQ(config->model_params().select("charge").value(0), 0.);
  EXPECT_EQ(config->model_params().select("charge").value(1), 0.);
  EXPECT_EQ(config->model_params().select("charge").value(2), -0.8476);
  EXPECT_EQ(config->model_params().select("charge").value(3), 0.4238);
  config->model_params().check();
}

TEST(Configuration, xyz_euler_file) {
  auto config = MakeConfiguration({
    {"particle_type", "euler:../particle/euler.txt"},
    {"xyz_euler_file", "../plugin/configuration/test/data/euler.xyze"}});
  EXPECT_NEAR(200, config->domain().side_length(0), 1e-6);
  EXPECT_NEAR(35.652456, config->site_coord(0, 0, 0), 1e-6);
  Euler euler;
  config->site_euler(0, 0, &euler);
  EXPECT_NEAR(-2.7106179, euler.phi(), 1e-6);
}

TEST(Configuration, 2dfstprt_with_xyz) {
  auto config = MakeConfiguration({
    {"particle_type", "atom:../particle/atom2d.txt"},
    {"xyz_file", "../plugin/configuration/test/data/2d.xyz"}});
}

//TEST(Configuration, param_mixing_file) {
//  auto config = MakeConfiguration({
//    {"particle_type", "../particle/spce.txt"},
//    {"cubic_side_length", "8"},
//    {"epsilon_mixing_file", "../plugin/configuration/test/data/eps_mix.txt"}});
//  EXPECT_NEAR(1.51, config->model_params().select("epsilon").mixed_value(0, 0), NEAR_ZERO);
//  EXPECT_NEAR(6.8, config->model_params().select("epsilon").mixed_value(0, 1), NEAR_ZERO);
//}

TEST(Configuration, model_param_file) {
  auto config = MakeConfiguration({
    {"particle_type", "co2:../particle/dimer_mie_CO2.txt,n2:../particle/dimer_mie_N2.txt"},
    {"cubic_side_length", "8"},
    {"model_param_file", "../particle/combining/mie_model_parameters.txt"}
  });
  std::vector<std::string> site_names;
  config->site_type_names(&site_names);
  EXPECT_EQ("CO2", site_names[0]);
  EXPECT_EQ("N", site_names[1]);
  EXPECT_EQ(2, static_cast<int>(site_names.size()));
  EXPECT_NEAR(182.364, config->model_params().select("epsilon").value(0), NEAR_ZERO);
  EXPECT_NEAR(182.364, config->model_params().select("epsilon").mixed_value(0, 0), NEAR_ZERO);
  EXPECT_NEAR(121.5, config->model_params().select("epsilon").mixed_value(0, 1), NEAR_ZERO);
  EXPECT_NEAR(49.590, config->model_params().select("epsilon").mixed_value(1, 1), NEAR_ZERO);
  EXPECT_NEAR(20.27, config->model_params().select("mie_lambda_r").mixed_value(0, 1), NEAR_ZERO);
}

TEST(Configuration, site_name_order) {
  auto config = MakeConfiguration({{"particle_type", "spce:../plugin/configuration/test/data/spce_inverted.txt"},
                                   {"add_num_spce_particles", "1"}});
  EXPECT_EQ(config->unique_types().site_name(0, 0), "H");
  EXPECT_EQ(config->unique_types().site_name(0, 1), "O");
  EXPECT_EQ(config->unique_types().site_type(0, 0), 0);
  EXPECT_EQ(config->unique_types().site_type(0, 1), 1);
  EXPECT_EQ(config->model_params().select("sigma").value(0), 0);
  EXPECT_EQ(config->model_params().select("sigma").value(1), 3.16555789);
  EXPECT_EQ(config->particle_types().site_name(0, 0), "O1");
  EXPECT_EQ(config->particle_types().site_name(0, 1), "H1");
  EXPECT_EQ(config->particle_types().site_name(0, 2), "H2");
  EXPECT_EQ(config->particle_types().site_type(0, 0), 1);
  EXPECT_EQ(config->particle_types().site_type(0, 1), 0);
  EXPECT_EQ(config->particle_types().site_type(0, 2), 0);
  FileXYZ().write("tmp/ttt.xyz", *config);
}

TEST(Configuration, euler2d) {
  auto config = MakeConfiguration({{"particle_type", "p:../plugin/aniso/particle/aniso_l3_2d.txt"},
                                   {"add_num_p_particles", "1"}});
  EXPECT_TRUE(config->is_site_type_anisotropic(0));
}

}  // namespace feasst
