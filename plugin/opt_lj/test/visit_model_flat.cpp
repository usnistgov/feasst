#include <cmath>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "configuration/include/particle_factory.h"
#include "utils/include/io.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "configuration/include/model_params.h"
#include "system/include/lennard_jones.h"
#include "system/include/model_two_body_factory.h"
#include "system/include/visit_model.h"
#include "system/include/potential.h"
#include "system/include/potential_factory.h"
#include "system/include/system.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/trial_rotate.h"
#include "monte_carlo/include/metropolis.h"
#include "steppers/include/check_energy.h"
#include "models/include/lennard_jones_alpha.h"
#include "models/include/lennard_jones_cut_shift.h"
#include "models/include/lennard_jones_force_shift.h"
#include "charge/include/charge_screened.h"
#include "charge/include/charge_screened_intra.h"
#include "charge/include/charge_self.h"
#include "system/include/visit_model_bond.h"
#include "system/include/visit_model_cutoff_outer.h"
#include "system/include/visit_model_cell.h"
#include "system/include/hard_sphere.h"
#include "system/include/long_range_corrections.h"
#include "chain/include/trial_particle_pivot.h"
#include "monte_carlo/include/trial_add.h"
#include "math/include/histogram.h"
#include "flat_histogram/include/flat_histogram.h"
#include "flat_histogram/include/macrostate_num_particles.h"
#include "flat_histogram/include/transition_matrix.h"
#include "actions/include/run.h"
#include "actions/include/remove.h"
#include "charge/include/trial_add_multiple.h"
#include "charge/include/trial_remove_multiple.h"
#include "morph/include/trial_position_swap.h"
#include "model_expanded/include/model_expanded.h"
#include "opt_lj/include/visit_model_flat.h"

namespace feasst {

// Three chains with three site types are the rigid framework, and twenty
// trimers with two site types are the mobile particles.
// All are placed at random positions, so overlaps are expected.
Configuration framework_config(const bool tilted, const int num_mof = 3,
                                const bool is_strongly_tilted = false) {
  argtype args = {{"side_length", "9,10,11"},
    {"particle_type", "mof:../particle/chain10_3types.txt,"
                      "trimer:../particle/trimer.txt"},
    {"add_num_mof_particles", str(num_mof)},
    {"add_num_trimer_particles", "20"}};
  if (is_strongly_tilted) {
    args.insert({"xy", "4."});
    args.insert({"xz", "-4."});
    args.insert({"yz", "4.5"});
  } else if (tilted) {
    args.insert({"xy", "1."});
    args.insert({"xz", "-1.5"});
    args.insert({"yz", "0.8"});
  }
  Configuration config(args);
  RandomMT19937 random(argtype({{"seed", "123"}}));
  for (int part = 0; part < config.num_particles(); ++part) {
    Select select;
    select.add_particle(config.particle(part), part);
    config.displace_particle(select, config.domain().random_position(&random));
  }
  return config;
}

void expect_near_relative(const double expected, const double actual) {
  EXPECT_NEAR(expected, actual, 1e-12*std::max(1., std::abs(expected)));
}

// Compare the optimized visitor against VisitModel for the given model.
void compare_with_visit_model(const bool tilted,
                              std::shared_ptr<ModelTwoBody> model) {
  Configuration config = framework_config(tilted);
  EXPECT_EQ(5, config.num_site_types());
  const int mof_type = config.particle_name_to_type("mof");
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  auto opt = std::make_shared<VisitModelFlat>(
    argtype({{"rigid_particle_type", "mof"}}));
  opt->precompute(&config, config.get_model_params());
  EXPECT_EQ(0, opt->num_cached_sites());

  // entire configuration
  ref.compute(model.get(), config.model_params(), &config);
  opt->compute(model.get(), config.model_params(), &config);
  EXPECT_EQ(30, opt->num_cached_sites());
  EXPECT_NE(0., ref.energy());
  expect_near_relative(ref.energy(), opt->energy());
  opt->check(config);
  opt->check_unoptimized(model.get(), config.model_params(), &config, 0,
                         opt->energy(), 0., 11);
  TRY(
    opt->check_unoptimized(model.get(), config.model_params(), &config, 0,
                           opt->energy()*(1. + 1e-6), 0., 11);
    CATCH_PHRASE("VisitModelFlat");
  );

  // each particle
  std::vector<int> mobile, framework;
  int num_mobile_interacting = 0;
  for (int part = 0; part < config.num_particles(); ++part) {
    Select select;
    select.add_particle(config.particle(part), part);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    if (config.particle(part).type() == mof_type) {
      framework.push_back(part);
      // the framework is given to VisitModel
      EXPECT_EQ(ref.energy(), opt->energy());
    } else {
      mobile.push_back(part);
      if (ref.energy() != 0.) {
        ++num_mobile_interacting;
      }
      expect_near_relative(ref.energy(), opt->energy());
    }
  }
  EXPECT_EQ(3, static_cast<int>(framework.size()));
  EXPECT_EQ(20, static_cast<int>(mobile.size()));
  EXPECT_GT(num_mobile_interacting, 10);

  // one site of a mobile particle
  {
    Select select;
    select.add_site(mobile[1], 2);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
  }

  // more than one mobile particle
  {
    Select select;
    select.add_particle(config.particle(mobile[0]), mobile[0]);
    select.add_particle(config.particle(mobile[3]), mobile[3]);
    select.add_particle(config.particle(mobile[4]), mobile[4]);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
  }

  // a mobile and a framework particle
  {
    Select select;
    select.add_particle(config.particle(mobile[2]), mobile[2]);
    select.add_particle(config.particle(framework[1]), framework[1]);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    EXPECT_EQ(ref.energy(), opt->energy());
  }

  // move a framework particle and finalize. The cache is updated.
  {
    Select select;
    select.add_particle(config.particle(framework[2]), framework[2]);
    config.displace_particle(select, Position({0.3, -1.2, 2.1}));
    opt->finalize(select, &config);
    Select one;
    one.add_particle(config.particle(mobile[5]), mobile[5]);
    ref.compute(model.get(), config.model_params(), one, &config);
    opt->compute(model.get(), config.model_params(), one, &config);
    expect_near_relative(ref.energy(), opt->energy());
    ref.compute(model.get(), config.model_params(), &config);
    opt->compute(model.get(), config.model_params(), &config);
    expect_near_relative(ref.energy(), opt->energy());
    opt->check(config);
  }

  // a serialized copy rebuilds the cache
  {
    std::shared_ptr<VisitModel> opt2 = test_serialize<VisitModelFlat,
      VisitModel>(*opt);
    Select one;
    one.add_particle(config.particle(mobile[6]), mobile[6]);
    ref.compute(model.get(), config.model_params(), one, &config);
    opt2->compute(model.get(), config.model_params(), one, &config);
    expect_near_relative(ref.energy(), opt2->energy());
  }

  // moving the framework without finalize is found from its revision.
  {
    Select select;
    select.add_particle(config.particle(framework[0]), framework[0]);
    config.displace_particle(select, Position({0.1, 0., 0.}));
    opt->check(config);
    Select one;
    one.add_particle(config.particle(mobile[7]), mobile[7]);
    ref.compute(model.get(), config.model_params(), one, &config);
    opt->compute(model.get(), config.model_params(), one, &config);
    expect_near_relative(ref.energy(), opt->energy());
    opt->check(config);
  }
}

TEST(VisitModelFlat, lennard_jones) {
  compare_with_visit_model(false, MakeLennardJones());
}

TEST(VisitModelFlat, lennard_jones_triclinic) {
  compare_with_visit_model(true, MakeLennardJones());
}

// A factory is not exactly LennardJones, so Model::energy is called.
TEST(VisitModelFlat, generic_model) {
  for (const bool tilted : {false, true}) {
    auto factory = MakeModelTwoBodyFactory();
    factory->add(MakeLennardJones());
    compare_with_visit_model(tilted, factory);
  }
}

// With enough framework sites, they are sorted into cells and only those
// that may be within the cutoff are considered.
// A cutoff of 4.4 is nearly half of the smallest side length, such that
// entire rows or all cells are considered.
TEST(VisitModelFlat, cells) {
  // not tilted, tilted, and strongly tilted with more and smaller cells.
  for (const int tilt : {0, 1, 2}) {
    for (const double cutoff : {1.5, 3., 4.4}) {
      if (tilt == 2 && cutoff > 4.) {
        continue;
      }
      for (const std::string energy_cache : {"false", "true"}) {
        const int num_mof = (tilt == 2) ? 100 : 40;
        Configuration config = framework_config(tilt > 0, num_mof, tilt == 2);
        for (int type1 = 0; type1 < config.num_site_types(); ++type1) {
          for (int type2 = 0; type2 < config.num_site_types(); ++type2) {
            config.set_model_param("cutoff", type1, type2, cutoff);
          }
        }
        auto model = MakeLennardJones();
        model->precompute(&config, config.get_model_params());
        VisitModel ref;
        ref.precompute(&config, config.get_model_params());
        auto opt = std::make_shared<VisitModelFlat>(argtype({
          {"rigid_particle_type", "mof"},
          {"rigid_energy_cache", energy_cache}}));
        opt->precompute(&config, config.get_model_params());
        ref.compute(model.get(), config.model_params(), &config);
        opt->compute(model.get(), config.model_params(), &config);
        EXPECT_EQ(10*num_mof, opt->num_cached_sites());
        expect_near_relative(ref.energy(), opt->energy());
        const int mof_type = config.particle_name_to_type("mof");
        int num_mobile_interacting = 0;
        for (int part = 0; part < config.num_particles(); ++part) {
          if (config.particle(part).type() != mof_type) {
            Select select;
            select.add_particle(config.particle(part), part);
            ref.compute(model.get(), config.model_params(), select, &config);
            opt->compute(model.get(), config.model_params(), select, &config);
            if (ref.energy() != 0.) {
              ++num_mobile_interacting;
            }
            expect_near_relative(ref.energy(), opt->energy());
          }
        }
        EXPECT_GT(num_mobile_interacting, 15);

        // one mobile particle at many random positions
        RandomMT19937 random(argtype({{"seed", "456"}}));
        int mobile = 0;
        while (config.particle(mobile).type() == mof_type) {
          ++mobile;
        }
        Select select;
        select.add_particle(config.particle(mobile), mobile);
        for (int position = 0; position < 300; ++position) {
          config.displace_particle(select,
            config.domain().random_position(&random));
          ref.compute(model.get(), config.model_params(), select, &config);
          opt->compute(model.get(), config.model_params(), select, &config);
          expect_near_relative(ref.energy(), opt->energy());
        }
        opt->check(config);
      }
    }
  }
}

// The energy with the framework is remembered for the last two positions of
// a particle, and forgotten if the parameters change.
TEST(VisitModelFlat, rigid_energy_cache) {
  Configuration config = framework_config(true, 40);
  for (const std::string site1 : {"A", "R"}) {
    for (const std::string site2 : {"A", "R"}) {
      config.set_model_param("cutoff",
        config.site_type_name_to_index(site1),
        config.site_type_name_to_index(site2), 0.);
    }
  }
  auto model = MakeLennardJones();
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  auto opt = std::make_shared<VisitModelFlat>(
    argtype({{"rigid_particle_type", "mof"}}));
  opt->precompute(&config, config.get_model_params());
  const int mof_type = config.particle_name_to_type("mof");
  int part = 0;
  while (config.particle(part).type() == mof_type) {
    ++part;
  }
  Select select;
  select.add_particle(config.particle(part), part);

  // first position
  ref.compute(model.get(), config.model_params(), select, &config);
  opt->compute(model.get(), config.model_params(), select, &config);
  const double en1 = opt->energy();
  EXPECT_NE(0., en1);
  expect_near_relative(ref.energy(), en1);
  opt->compute(model.get(), config.model_params(), select, &config);
  EXPECT_EQ(en1, opt->energy());

  // second and third positions, and return to each
  const std::vector<Position> displacements = {Position({0.4, -0.3, 0.2}),
    Position({-0.4, 0.3, -0.2}), Position({0.4, -0.3, 0.2}),
    Position({1.1, 0.7, -0.9}), Position({0.3, 0.3, 0.3}),
    Position({-0.3, -0.3, -0.3})};
  for (const Position& displacement : displacements) {
    config.displace_particle(select, displacement);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
  }

  // only some of the sites of the particle
  {
    Select site;
    site.add_site(part, 1);
    ref.compute(model.get(), config.model_params(), site, &config);
    opt->compute(model.get(), config.model_params(), site, &config);
    EXPECT_NE(0., ref.energy());
    expect_near_relative(ref.energy(), opt->energy());
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
  }

  // a change in a parameter is not remembered
  const double before = opt->energy();
  config.set_model_param("epsilon", config.site_type_name_to_index("A"),
    config.site_type_name_to_index("0"), 2.345);
  ref.compute(model.get(), config.model_params(), select, &config);
  opt->compute(model.get(), config.model_params(), select, &config);
  EXPECT_NE(before, opt->energy());
  expect_near_relative(ref.energy(), opt->energy());

  // a change in the framework is not remembered
  Select mof;
  mof.add_particle(config.particle(0), 0);
  EXPECT_EQ(mof_type, config.particle(0).type());
  config.displace_particle(mof, Position({0.3, -1.2, 2.1}));
  opt->finalize(mof, &config);
  ref.compute(model.get(), config.model_params(), select, &config);
  opt->compute(model.get(), config.model_params(), select, &config);
  expect_near_relative(ref.energy(), opt->energy());
}

// The interactions between mobile particles are computed from copies of
// their positions after the first finalize, which are updated as particles are
// moved, removed and added.
// If not framework, the chains are also mobile particles.
void compare_mobile_pairs(const bool tilted, const bool energy_cache,
                          const bool framework = true) {
  Configuration config = framework_config(tilted, 40);
  auto model = MakeLennardJones();
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  argtype args = {{"rigid_energy_cache", str(energy_cache)}};
  if (framework) {
    args.insert({"rigid_particle_type", "mof"});
  }
  auto opt = std::make_shared<VisitModelFlat>(args);
  opt->precompute(&config, config.get_model_params());
  const int mof_type = config.particle_name_to_type("mof");
  const int trimer_type = config.particle_name_to_type("trimer");
  std::vector<int> mobile;
  for (int part = 0; part < config.num_particles(); ++part) {
    if (config.particle(part).type() != mof_type) {
      mobile.push_back(part);
    }
  }
  ASSERT(mobile.size() == 20, "size: " << mobile.size());
  auto expect_each_particle = [&]() {
    int num_interacting = 0;
    for (const int part : config.selection_of_all().particle_indices()) {
      if (!framework || config.select_particle(part).type() != mof_type) {
        Select select;
        select.add_particle(config.select_particle(part), part);
        ref.compute(model.get(), config.model_params(), select, &config);
        opt->compute(model.get(), config.model_params(), select, &config);
        expect_near_relative(ref.energy(), opt->energy());
        if (ref.energy() != 0.) {
          ++num_interacting;
        }
      }
    }
    EXPECT_GT(num_interacting, 10);
  };
  expect_each_particle();

  // the first finalize copies the mobile sites
  {
    Select select;
    select.add_particle(config.particle(mobile[5]), mobile[5]);
    opt->finalize(select, &config);
  }
  opt->check(config);
  expect_each_particle();

  // accepted and rejected moves
  RandomMT19937 random(argtype({{"seed", "321"}}));
  int num_moves = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int part = mobile[random.uniform(0, 19)];
    ++num_moves;
    Select select;
    select.add_particle(config.select_particle(part), part);
    std::vector<Position> old_particle;
    config.particles().site_positions(part, &old_particle);
    Position displacement = config.domain().random_position(&random);
    if (trial % 2 == 0) {
      displacement.multiply(0.05);
    }
    config.displace_particle(select, displacement);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
    if (trial % 3 == 0) {
      config.replace_position(select, old_particle);
    } else {
      opt->finalize(select, &config);
    }
    // another particle sees the new or old position
    const int other = mobile[(trial + 7) % 20];
    if (other != part) {
      Select select2;
      select2.add_particle(config.select_particle(other), other);
      ref.compute(model.get(), config.model_params(), select2, &config);
      opt->compute(model.get(), config.model_params(), select2, &config);
      expect_near_relative(ref.energy(), opt->energy());
    }
  }
  EXPECT_EQ(200, num_moves);
  opt->check(config);
  expect_each_particle();

  // remove particles, as in System::finalize
  for (const int part : {mobile[4], mobile[9], mobile[17]}) {
    EXPECT_NE(mof_type, config.select_particle(part).type());
    Select select;
    select.add_particle(config.select_particle(part), part);
    select.set_trial_state(2);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
    config.remove_particle(select);
    opt->finalize(select, &config);
  }
  opt->check(config);
  expect_each_particle();

  // add particles, which reuse the indices of removed particles
  for (int add = 0; add < 5; ++add) {
    config.add_particle_of_type(trimer_type);
    const int part = config.newest_particle_index();
    Select select;
    select.add_particle(config.select_particle(part), part);
    config.displace_particle(select, config.domain().random_position(&random));
    select.set_trial_state(3);
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
    opt->finalize(select, &config);
  }
  opt->check(config);
  expect_each_particle();

  // a selection of two mobile particles
  {
    Select select;
    for (const int part : {mobile[6], mobile[12]}) {
      EXPECT_NE(mof_type, config.select_particle(part).type());
      select.add_particle(config.select_particle(part), part);
    }
    config.displace_particles(select, Position({0.3, -0.2, 0.1}));
    ref.compute(model.get(), config.model_params(), select, &config);
    opt->compute(model.get(), config.model_params(), select, &config);
    expect_near_relative(ref.energy(), opt->energy());
    opt->finalize(select, &config);
  }
  opt->check(config);
  expect_each_particle();

  // the entire configuration
  ref.compute(model.get(), config.model_params(), &config);
  opt->compute(model.get(), config.model_params(), &config);
  expect_near_relative(ref.energy(), opt->energy());

  // a mobile particle that moves without finalize is copied again.
  {
    Select select;
    select.add_particle(config.select_particle(mobile[8]), mobile[8]);
    config.displace_particle(select, Position({0.1, 0., 0.}));
    opt->check(config);
    expect_each_particle();
    opt->check(config);
  }
}

TEST(VisitModelFlat, mobile_pairs) {
  for (const bool tilted : {false, true}) {
    for (const bool energy_cache : {false, true}) {
      compare_mobile_pairs(tilted, energy_cache);
    }
    compare_mobile_pairs(tilted, true, false);
  }
}

// A framework of CO2 and mobile SPC/E with charges, for models given by
// PairTerms (fused) and not (one call for each type).
void compare_charges(const bool tilted, std::shared_ptr<ModelTwoBody> model,
                     const bool framework = true) {
  argtype args = {{"side_length", "30,31,32"},
    {"particle_type", "mof:../particle/co2_epm2.txt,"
                      "spce:../particle/spce_new.txt"},
    {"add_num_mof_particles", "40"},
    {"add_num_spce_particles", "15"}};
  if (tilted) {
    args.insert({"xy", "2."});
    args.insert({"xz", "-3."});
    args.insert({"yz", "1.5"});
  }
  Configuration config(args);
  config.add_model_param("alpha", 5.6/30.);
  RandomMT19937 random(argtype({{"seed", "123"}}));
  for (int part = 0; part < config.num_particles(); ++part) {
    Select select;
    select.add_particle(config.particle(part), part);
    config.displace_particle(select, config.domain().random_position(&random));
  }
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  argtype opt_args = {{"rigid_energy_cache", "false"}};
  if (framework) {
    opt_args.insert({"rigid_particle_type", "mof"});
  }
  auto opt = std::make_shared<VisitModelFlat>(opt_args);
  opt->precompute(&config, config.get_model_params());
  ref.compute(model.get(), config.model_params(), &config);
  opt->compute(model.get(), config.model_params(), &config);
  expect_near_relative(ref.energy(), opt->energy());
  const int mof_type = config.particle_name_to_type("mof");
  int num_interacting = 0;
  for (int pos = 0; pos < 40; ++pos) {
    for (int part = 0; part < config.num_particles(); ++part) {
      if (!framework || config.particle(part).type() != mof_type) {
        Select select;
        select.add_particle(config.particle(part), part);
        if (pos > 0) {
          config.displace_particle(select,
            config.domain().random_position(&random));
        }
        ref.compute(model.get(), config.model_params(), select, &config);
        opt->compute(model.get(), config.model_params(), select, &config);
        expect_near_relative(ref.energy(), opt->energy());
        if (std::abs(ref.energy()) > 1e-3 && std::abs(ref.energy()) < 1e10) {
          ++num_interacting;
        }
      }
    }
  }
  EXPECT_GT(num_interacting, 300);
}

TEST(VisitModelFlat, charges) {
  for (const bool tilted : {false, true}) {
    for (const std::string table : {"0", "2e4"}) {
      compare_charges(tilted, MakeModelTwoBodyFactory(MakeLennardJones(),
        MakeChargeScreened({{"erfc_table_size", table}})));
      compare_charges(tilted, MakeModelTwoBodyFactory(
        MakeLennardJonesForceShift(),
        MakeChargeScreened({{"erfc_table_size", table}})));
      compare_charges(tilted, MakeModelTwoBodyFactory(
        MakeLennardJonesCutShift(),
        MakeChargeScreened({{"erfc_table_size", table}})));
    }
    compare_charges(tilted, MakeChargeScreened());
    compare_charges(tilted, MakeLennardJonesForceShift());
    // without a framework
    for (const std::string table : {"0", "2e4"}) {
      compare_charges(tilted, MakeModelTwoBodyFactory(MakeLennardJones(),
        MakeChargeScreened({{"erfc_table_size", table}})), false);
    }
    compare_charges(tilted, MakeModelTwoBodyFactory(
      std::make_shared<LennardJonesAlpha>(argtype({{"alpha", "12"}})),
      MakeChargeScreened()), false);
    // not given by PairTerms
    compare_charges(tilted, std::make_shared<LennardJonesAlpha>(
      argtype({{"alpha", "12"}})));
    compare_charges(tilted, MakeModelTwoBodyFactory(
      std::make_shared<LennardJonesAlpha>(argtype({{"alpha", "12"}})),
      MakeChargeScreened()));
  }
}

// If the cutoffs between mobile sites are zero, they are skipped.
TEST(VisitModelFlat, zero_cutoff) {
  Configuration config = framework_config(true);
  for (const std::string site1 : {"A", "R"}) {
    for (const std::string site2 : {"A", "R"}) {
      config.set_model_param("cutoff",
        config.site_type_name_to_index(site1),
        config.site_type_name_to_index(site2), 0.);
    }
  }
  auto model = MakeLennardJones();
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  auto opt = std::make_shared<VisitModelFlat>(
    argtype({{"rigid_particle_type", "mof"}}));
  opt->precompute(&config, config.get_model_params());
  ref.compute(model.get(), config.model_params(), &config);
  opt->compute(model.get(), config.model_params(), &config);
  EXPECT_NE(0., ref.energy());
  expect_near_relative(ref.energy(), opt->energy());
  const int mof_type = config.particle_name_to_type("mof");
  for (int part = 0; part < config.num_particles(); ++part) {
    if (config.particle(part).type() != mof_type) {
      Select select;
      select.add_particle(config.particle(part), part);
      ref.compute(model.get(), config.model_params(), select, &config);
      opt->compute(model.get(), config.model_params(), select, &config);
      expect_near_relative(ref.energy(), opt->energy());
    }
  }
}

// Changes of the Configuration without finalize, as in the earlier stages of
// a trial with more than one stage, or by the user, are found from the
// revisions of the particles, and the energies are the same as VisitModel.
void compare_changes_without_finalize(const bool tilted,
                                      const bool energy_cache,
                                      const bool framework = true) {
  Configuration config = framework_config(tilted, 40);
  // Give the site types of the trimer different parameters.
  const int type_a = config.site_type_name_to_index("A");
  const int type_r = config.site_type_name_to_index("R");
  config.set_model_param("epsilon", type_r, 0.5);
  config.set_model_param("sigma", type_r, 1.2);
  auto model = MakeLennardJones();
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  argtype args = {{"rigid_energy_cache", str(energy_cache)}};
  if (framework) {
    args.insert({"rigid_particle_type", "mof"});
  }
  auto opt = std::make_shared<VisitModelFlat>(args);
  opt->precompute(&config, config.get_model_params());
  const int mof_type = config.particle_name_to_type("mof");
  const int trimer_type = config.particle_name_to_type("trimer");
  auto mobile = [&]() {
    std::vector<int> parts;
    for (const int part : config.selection_of_all().particle_indices()) {
      if (config.select_particle(part).type() != mof_type) {
        parts.push_back(part);
      }
    }
    return parts;
  };
  auto one = [&](const int part) {
    Select select;
    select.add_particle(config.select_particle(part), part);
    return select;
  };
  // Compare each mobile particle twice (the second may be remembered), and
  // the entire configuration.
  auto computed = [&]() {
    if (framework) {
      return mobile();
    }
    return config.selection_of_all().particle_indices();
  };
  auto expect_all = [&]() {
    for (int repeat = 0; repeat < 2; ++repeat) {
      for (const int part : computed()) {
        const Select select = one(part);
        ref.compute(model.get(), config.model_params(), select, &config);
        opt->compute(model.get(), config.model_params(), select, &config);
        expect_near_relative(ref.energy(), opt->energy());
      }
    }
    ref.compute(model.get(), config.model_params(), &config);
    opt->compute(model.get(), config.model_params(), &config);
    expect_near_relative(ref.energy(), opt->energy());
    opt->check(config);
  };
  expect_all();
  const std::vector<int> parts = mobile();
  ASSERT(parts.size() == 20, "size: " << parts.size());

  // move particles without finalize
  RandomMT19937 random(argtype({{"seed", "789"}}));
  for (int move = 0; move < 5; ++move) {
    const Select select = one(parts[move]);
    config.displace_particle(select, config.domain().random_position(&random));
    expect_all();
  }

  // make a particle unphysical and physical
  config.set_selection_physical(one(parts[6]), false);
  expect_all();
  config.set_selection_physical(one(parts[6]), true);
  expect_all();

  // remove particles, and add particles (the first ones reuse the ghosts)
  config.remove_particle(one(parts[7]));
  expect_all();
  config.remove_particle(one(parts[8]));
  expect_all();
  for (int add = 0; add < 4; ++add) {
    config.add_particle_of_type(trimer_type);
    const int part = config.newest_particle_index();
    config.displace_particle(one(part),
                             config.domain().random_position(&random));
    expect_all();
  }

  // change the type of a site of all trimers, and back
  config.set_site_type(trimer_type, 0, type_r);
  expect_all();
  config.set_site_type(trimer_type, 0, type_a);
  expect_all();

  // move a framework particle, and make one unphysical
  config.displace_particle(one(0), Position({0.2, 0.3, -0.4}));
  expect_all();
  config.set_selection_physical(one(1), false);
  expect_all();
  config.set_selection_physical(one(1), true);
  expect_all();

  // change the domain without change_volume
  config.set_side_lengths(Position({9.5, 10.5, 11.5}));
  expect_all();
  config.change_volume(-20., {{"dimension", "-1"}});
  expect_all();

  // change a parameter
  config.set_model_param("epsilon", type_a, 1.3);
  expect_all();
}

void test_changes_without_finalize(const bool tilted) {
  for (const bool energy_cache : {false, true}) {
    compare_changes_without_finalize(tilted, energy_cache);
  }
  compare_changes_without_finalize(tilted, true, false);
}

TEST(VisitModelFlat, changes_without_finalize_untilted) {
  test_changes_without_finalize(false);
}

TEST(VisitModelFlat, changes_without_finalize_tilted) {
  test_changes_without_finalize(true);
}

// The energy with the framework is not remembered for ModelExpanded, which
// may change the model without changing the Configuration or parameters.
TEST(VisitModelFlat, model_expanded) {
  Configuration config = framework_config(false, 40);
  auto model = MakeModelExpanded();
  model->add(MakeLennardJones());
  model->add(MakeLennardJonesCutShift());
  model->add(std::make_shared<LennardJonesAlpha>(argtype({{"alpha", "12"}})));
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  auto opt = std::make_shared<VisitModelFlat>(
    argtype({{"rigid_particle_type", "mof"}}));
  opt->precompute(&config, config.get_model_params());
  const int mof_type = config.particle_name_to_type("mof");
  int num_different = 0;
  for (const int index : {0, 1, 2, 1, 0, 2}) {
    model->set_model_index(index);
    for (int part = 0; part < config.num_particles(); ++part) {
      if (config.particle(part).type() != mof_type) {
        Select select;
        select.add_particle(config.particle(part), part);
        opt->compute(model.get(), config.model_params(), select, &config);
        const double before = opt->energy();
        ref.compute(model.get(), config.model_params(), select, &config);
        opt->compute(model.get(), config.model_params(), select, &config);
        expect_near_relative(ref.energy(), opt->energy());
        EXPECT_EQ(before, opt->energy());
        model->set_model_index((index + 1) % 3);
        ref.compute(model.get(), config.model_params(), select, &config);
        opt->compute(model.get(), config.model_params(), select, &config);
        expect_near_relative(ref.energy(), opt->energy());
        if (std::abs(before - opt->energy()) > 1e-8) {
          ++num_different;
        }
        model->set_model_index(index);
      }
    }
  }
  EXPECT_GT(num_different, 50);
}

// A mobile site at nearly the cutoff from a framework site interacts if, and
// only if, it does for VisitModel, because the squared distance is computed
// with the same operations.
TEST(VisitModelFlat, cutoff_boundary) {
  for (const bool tilted : {false, true}) {
    argtype args = {{"side_length", "9,10,11"},
      {"particle_type", "mof:../particle/lj.txt,fluid:../particle/lj.txt"},
      {"add_num_mof_particles", "1"},
      {"add_num_fluid_particles", "1"}};
    if (tilted) {
      args.insert({"xy", "1."});
      args.insert({"xz", "-1.5"});
      args.insert({"yz", "0.8"});
    }
    Configuration config(args);
    auto model = MakeLennardJones();
    model->precompute(&config, config.get_model_params());
    VisitModel ref;
    ref.precompute(&config, config.get_model_params());
    auto opt = std::make_shared<VisitModelFlat>(argtype({
      {"rigid_particle_type", "mof"}, {"rigid_energy_cache", "false"}}));
    opt->precompute(&config, config.get_model_params());
    const double cutoff = 3.;
    RandomMT19937 random(argtype({{"seed", "135"}}));
    int num_in = 0, num_out = 0;
    Select mof, fluid;
    mof.add_particle(config.particle(0), 0);
    fluid.add_particle(config.particle(1), 1);
    for (int sample = 0; sample < 20000; ++sample) {
      const Position center = config.domain().random_position(&random);
      Position unit(3);
      random.unit_sphere_surface(&unit);
      const int ulps = sample % 9 - 4;
      const double distance = cutoff*(1. + 1.1e-16*ulps);
      Position fluid_position = unit;
      fluid_position.multiply(distance);
      fluid_position.add(center);
      config.update_positions({center.coord(), fluid_position.coord()});
      config.wrap_particle(1);
      ref.compute(model.get(), config.model_params(), fluid, &config);
      opt->compute(model.get(), config.model_params(), fluid, &config);
      EXPECT_EQ(ref.energy() == 0., opt->energy() == 0.);
      expect_near_relative(ref.energy(), opt->energy());
      if (ref.energy() == 0.) {
        ++num_out;
      } else {
        ++num_in;
      }
    }
    EXPECT_GT(num_in, 1000);
    EXPECT_GT(num_out, 1000);
  }
}

// Grand canonical simulation of two types of single sites in a framework.
// After particles are added, TrialPositionSwap has two stages without a
// reference potential, so that the first stage changes the type of a
// particle before the energy of the second stage is computed.
// TrialAddMultiple and TrialRemoveMultiple use a reference potential, as
// they require, so the optimized visitor computes a selection of two
// particles.
// CheckEnergy compares the optimized visitor against VisitModel.
TEST(MonteCarlo, visit_model_flat_stages) {
  for (const std::string energy_cache : {"false", "true"}) {
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "456"}}));
    // The site type of b, named 1, has different parameters than that of a.
    mc.add(MakeConfiguration({{"cubic_side_length", "9"},
      {"particle_type", "a:../particle/lj.txt,b:../particle/atom.txt,"
                        "mof:../particle/chain10_3types.txt"},
      {"add_num_mof_particles", "1"},
      {"sigma1", "1.25"}, {"epsilon1", "0.6"}}));
    EXPECT_EQ(1.25, mc.configuration().model_params().select("sigma").value(1));
    mc.add(MakePotential(MakeLennardJones()));
    mc.add_to_optimized(MakePotential(MakeLennardJones(),
      std::make_shared<VisitModelFlat>(argtype({
        {"rigid_particle_type", "mof"},
        {"rigid_energy_cache", energy_cache}}))));
    mc.add_to_reference(MakePotential(MakeLennardJones()));
    mc.set(MakeThermoParams({{"beta", "1.2"},
                             {"chemical_potential", "-2.,-2.,-2."}}));
    mc.set(MakeMetropolis());
    mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "1."}}));
    mc.add(MakeTrialTransfer({{"particle_type", "a"}, {"weight", "1."}}));
    mc.add(MakeTrialTransfer({{"particle_type", "b"}, {"weight", "1."}}));
    mc.add(MakeCheckEnergy({{"trials_per_update", "50"},
                            {"tolerance", "1e-9"}}));
    mc.attempt(1e3);
    EXPECT_GT(mc.configuration().num_particles(), 20);
    mc.add(std::make_shared<TrialPositionSwap>(argtype({
      {"particle_type", "a"}, {"particle_type_morph", "b"},
      {"weight", "2."}})));
    mc.add(MakeTrialAddMultiple({{"particle_types", "a,b"},
      {"weight", "0.5"}, {"reference_index", "0"}}));
    mc.add(MakeTrialRemoveMultiple({{"particle_types", "a,b"},
      {"weight", "0.5"}, {"reference_index", "0"}}));
    mc.attempt(2e3);
    EXPECT_GT(mc.configuration().num_particles(), 20);
  }
}

// Grand canonical simulation of trimers with a chain as the framework.
// CheckEnergy compares the optimized visitor against VisitModel.
TEST(MonteCarlo, visit_model_flat_framework) {
  MonteCarlo mc;
  mc.set(MakeRandomMT19937({{"seed", "123"}}));
  mc.add(MakeConfiguration({{"cubic_side_length", "12"},
    {"particle_type", "fluid:../particle/trimer.txt,"
                      "mof:../particle/chain10_3types.txt"},
    {"add_num_mof_particles", "1"}}));
  mc.add(MakePotential(MakeLennardJones()));
  mc.add_to_optimized(MakePotential(MakeLennardJones(),
    std::make_shared<VisitModelFlat>(
      argtype({{"rigid_particle_type", "mof"}}))));
  mc.set(MakeThermoParams({{"beta", "1.2"},
                           {"chemical_potential", "-2.,-2."}}));
  mc.set(MakeMetropolis());
  mc.add(MakeTrialTranslate({{"particle_type", "fluid"}, {"weight", "1."},
                             {"tunable_param", "1."}}));
  mc.add(MakeTrialRotate({{"particle_type", "fluid"}, {"weight", "1."},
                          {"tunable_param", "20."}}));
  mc.add(MakeTrialTransfer({{"particle_type", "fluid"}, {"weight", "4."}}));
  mc.add(MakeCheckEnergy({{"trials_per_update", "1000"},
                          {"decimal_places", "8"}}));
  mc.attempt(1e4);
  EXPECT_GT(mc.configuration().num_particles(), 1);
}

}  // namespace feasst

namespace feasst {

// TIP4P water without a framework, with a dual-cut configurational bias
// transfer as in a flat histogram simulation of the fluid.
// CheckEnergy compares the optimized visitor against VisitModelCutoffOuter.
std::shared_ptr<MonteCarlo> tip4p_fluid(const std::string& pair_energies,
    const std::string& table, const int num_trials) {
  auto mc = std::make_shared<MonteCarlo>();
  mc->set(MakeRandomMT19937({{"seed", "2468"}}));
  mc->add(MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "water:../plugin/charge/particle/tip4p.txt"},
    {"group", "oxygen"}, {"oxygen_site_type", "O"}, {"cutoff", "9.5"}}));
  mc->get_system()->get_configuration()->add_model_param("alpha", 5.6/20.);
  auto factory = [&table]() {
    return MakeModelTwoBodyFactory(MakeLennardJones(),
      MakeChargeScreened({{"erfc_table_size", table}}));
  };
  mc->add(MakePotential(factory(), MakeVisitModelCutoffOuter()));
  mc->add_to_optimized(MakePotential(factory(),
    std::make_shared<VisitModelFlat>(
      argtype({{"pair_energies", pair_energies}}))));
  for (const bool optimized : {false, true}) {
    for (std::shared_ptr<Potential> potential : {
         MakePotential(MakeChargeScreenedIntra(), MakeVisitModelBond()),
         MakePotential(MakeChargeSelf()),
         MakePotential(MakeLongRangeCorrections())}) {
      if (optimized) {
        mc->add_to_optimized(potential);
      } else {
        mc->add(potential);
      }
    }
  }
  mc->add_to_reference(MakePotential(MakeHardSphere(),
    MakeVisitModelCell({{"min_length", "2.5"}, {"cell_group", "oxygen"}}),
    {{"group", "oxygen"}, {"cutoff", "2.5"}}));
  mc->set(MakeThermoParams({{"beta", "0.41"}, {"chemical_potential", "10"}}));
  mc->set(MakeMetropolis());
  mc->add(MakeTrialTranslate({{"weight", "30"}, {"particle_type", "water"},
                              {"tunable_param", "0.3"}}));
  mc->add(MakeTrialParticlePivot({{"weight", "20"},
    {"particle_type", "water"}, {"tunable_param", "0.5"}}));
  mc->add(MakeCheckEnergy({{"trials_per_update", "100"},
                           {"decimal_places", "8"}}));
  mc->add(MakeTrialAdd({{"weight", "50"}, {"particle_type", "water"}}));
  mc->run(MakeRun({{"until_num_particles", "80"}}));
  mc->run(MakeRemove({{"name", "TrialAdd"}}));
  mc->set(MakeThermoParams({{"beta", "0.41"},
                            {"chemical_potential", "-30"}}));
  mc->set(MakeFlatHistogram(MakeMacrostateNumParticles(
    Histogram({{"width", "1"}, {"max", "80"}, {"min", "74"}})),
    MakeTransitionMatrix({{"min_sweeps", "10"}})));
  mc->add(MakeTrialTransfer({{"weight", "50"}, {"particle_type", "water"},
                             {"num_steps", "4"}, {"reference_index", "0"}}));
  mc->attempt(num_trials);
  return mc;
}

void test_visit_model_flat_tip4p(const std::string& table) {
  for (const std::string pair_energies : {"true", "false"}) {
    auto mc = tip4p_fluid(pair_energies, table, 3000);
    EXPECT_GE(mc->configuration().num_particles(), 74);
    EXPECT_LE(mc->configuration().num_particles(), 80);
    const auto * opt = static_cast<const VisitModelFlat *>(
      &mc->system().optimized().potential(0).visit_model());
    ASSERT(opt->class_name() == "VisitModelFlat", "class: " <<
      opt->class_name());
    INFO(pair_energies << " sums " << opt->num_pair_sums() <<
         " restores " << opt->num_pair_restores());
    std::cout << "pair_energies " << pair_energies << " sums " <<
      opt->num_pair_sums() << " restores " << opt->num_pair_restores() <<
      " invalidations " << opt->num_pair_invalidations() << std::endl;
    if (pair_energies == "true") {
      EXPECT_GT(opt->num_pair_sums(), 2000);
      EXPECT_GT(opt->num_pair_restores(), 500);
      // only when particles are added with new indices, before the flat
      // histogram simulation
      EXPECT_LT(opt->num_pair_invalidations(), 90);
    } else {
      EXPECT_EQ(0, opt->num_pair_sums());
    }
  }
}

TEST(MonteCarlo, visit_model_flat_tip4p_table) {
  test_visit_model_flat_tip4p("2e4");
}

TEST(MonteCarlo, visit_model_flat_tip4p_no_table) {
  test_visit_model_flat_tip4p("0");
}

}  // namespace feasst

namespace feasst {

// TIP4P water at random positions, without a framework.
Configuration tip4p_config(const int num, const bool tilted) {
  argtype args = {{"side_length", "20,21,22"},
    {"particle_type", "water:../plugin/charge/particle/tip4p.txt"},
    {"add_num_water_particles", str(num)}, {"cutoff", "9.5"}};
  if (tilted) {
    args.insert({"xy", "2."});
    args.insert({"xz", "-3."});
    args.insert({"yz", "1.5"});
  }
  Configuration config(args);
  config.add_model_param("alpha", 5.6/20.);
  RandomMT19937 random(argtype({{"seed", "975"}}));
  for (int part = 0; part < config.num_particles(); ++part) {
    Select select;
    select.add_particle(config.particle(part), part);
    config.displace_particle(select, config.domain().random_position(&random));
  }
  return config;
}

// The pair energies are used for particles that did not change, and are
// restored after a particle returns to its previous positions.
TEST(VisitModelFlat, pair_energies) {
  for (const bool tilted : {false, true}) {
    Configuration config = tip4p_config(60, tilted);
    auto model = MakeModelTwoBodyFactory(MakeLennardJones(),
      MakeChargeScreened({{"erfc_table_size", "2e4"}}));
    model->precompute(&config, config.get_model_params());
    VisitModel ref;
    ref.precompute(&config, config.get_model_params());
    VisitModelFlat opt;
    opt.precompute(&config, config.get_model_params());
    auto one = [&](const int part) {
      Select select;
      select.add_particle(config.select_particle(part), part);
      return select;
    };
    auto expect_same = [&](const int part) {
      const Select select = one(part);
      ref.compute(model.get(), config.model_params(), select, &config);
      opt.compute(model.get(), config.model_params(), select, &config);
      expect_near_relative(ref.energy(), opt.energy());
      return ref.energy();
    };
    // The first energy of each particle is computed, and the second is the
    // sum of its pair energies.
    int num_interacting = 0;
    for (int part = 0; part < 60; ++part) {
      if (expect_same(part) != 0.) {
        ++num_interacting;
      }
    }
    EXPECT_GT(num_interacting, 50);
    EXPECT_EQ(0, opt.num_pair_sums());
    for (int part = 0; part < 60; ++part) {
      expect_same(part);
    }
    EXPECT_EQ(60, opt.num_pair_sums());

    // translations that are rejected (restored) or accepted (finalized)
    RandomMT19937 random(argtype({{"seed", "531"}}));
    int num_restores = 0;
    for (int trial = 0; trial < 300; ++trial) {
      const int part = random.uniform(0, 59);
      const Select select = one(part);
      expect_same(part);
      std::vector<Position> old_particle;
      config.particles().site_positions(part, &old_particle);
      Position displacement = config.domain().random_position(&random);
      displacement.multiply(0.1);
      config.displace_particle(select, displacement);
      expect_same(part);
      if (trial % 2 == 0) {
        config.replace_position(select, old_particle);
        ++num_restores;
      } else {
        opt.finalize(select, &config);
      }
      expect_same((part + 13) % 60);
    }
    EXPECT_EQ(num_restores, opt.num_pair_restores());
    // The old energies (three of five computations) are mostly sums.
    EXPECT_GT(opt.num_pair_sums(), 60 + 300);
    opt.check(config);

    // A particle that moved and returns is not restored if another particle
    // changed in the meantime.
    {
      const int part = 20, other = 21;
      std::vector<Position> old_particle;
      config.particles().site_positions(part, &old_particle);
      config.displace_particle(one(part), Position({0.4, -0.3, 0.2}));
      expect_same(part);
      config.displace_particle(one(other), Position({-0.2, 0.1, 0.3}));
      expect_same(other);
      config.replace_position(one(part), old_particle);
      expect_same(30);
      expect_same(part);
      expect_same(other);
    }
    // The same if another particle, within the cutoff, was removed.
    {
      const int part = 22, other = 23;
      Position near, other_pos;
      config.select_site_position(part, 0, &near);
      config.select_site_position(other, 0, &other_pos);
      near.subtract(other_pos);
      near.add(Position({3., 0., 0.}));
      config.displace_particle(one(other), near);
      expect_same(other);
      expect_same(part);
      std::vector<Position> old_particle;
      config.particles().site_positions(part, &old_particle);
      config.displace_particle(one(part), Position({0.4, -0.3, 0.2}));
      expect_same(part);
      config.remove_particle(one(other));
      expect_same(31);
      config.replace_position(one(part), old_particle);
      expect_same(32);
      expect_same(part);
      config.revive(one(other));
    }

    // A ghost that is computed and then added (as with delay_add of
    // PerturbAdd) uses its pending row only if it did not move.
    for (const bool moved : {false, true}) {
      const int part = moved ? 8 : 7;
      const Select select = one(part);
      config.remove_particle(select);
      expect_same(3);
      config.displace_particle(select, Position({0.5, 0.2, -0.1}));
      expect_same(part);
      if (moved) {
        config.displace_particle(select, Position({0.3, 0., 0.}));
      }
      config.revive(select);
      expect_same(11);
      expect_same(part);
      for (int part2 = 0; part2 < 60; ++part2) {
        expect_same(part2);
      }
    }
    opt.check(config);

    // the entire configuration stores all pair energies
    ref.compute(model.get(), config.model_params(), &config);
    opt.compute(model.get(), config.model_params(), &config);
    expect_near_relative(ref.energy(), opt.energy());
    const int64_t sums = opt.num_pair_sums();
    for (int part = 0; part < 60; ++part) {
      expect_same(part);
    }
    EXPECT_EQ(sums + 60, opt.num_pair_sums());

    // A particle that moves while its row is not valid (its old energy was
    // not computed after the rows became invalid) keeps no backup, so that
    // when it returns, the rows of other particles that were computed in the
    // meantime keep their energies with it.
    {
      const int part = 10, other = 11;
      Position near, other_pos;
      config.select_site_position(part, 0, &near);
      config.select_site_position(other, 0, &other_pos);
      near.subtract(other_pos);
      near.add(Position({3.2, 0., 0.}));
      config.displace_particle(one(other), near);
      expect_same(40);  // the rows are invalid after other changed
      std::vector<Position> old_particle;
      config.particles().site_positions(part, &old_particle);
      config.displace_particle(one(part), Position({0.3, -0.2, 0.1}));
      expect_same(part);
      expect_same(other);
      config.replace_position(one(part), old_particle);
      expect_same(other);
      expect_same(part);
    }
    opt.check(config);
  }
}

}  // namespace feasst
