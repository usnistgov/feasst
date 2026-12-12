#include <cmath>
#include <algorithm>
#include <memory>
#include <string>
#include "utils/test/utils.h"
#include "configuration/include/particle_factory.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_cell.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/metropolis.h"
#include "steppers/include/check_energy.h"
#include "many_body/include/stillinger_weber.h"
#include "many_body/include/visit_model_cell_opt_sw.h"

namespace feasst {

// mW at random positions, so overlaps are expected.
Configuration mw_config(const bool tilted) {
  argtype args = {{"side_length", "18,19,20"},
    {"particle_type", "mw:../plugin/many_body/particle/mw.txt"},
    {"add_num_mw_particles", "150"}};
  if (tilted) {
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

// Compare the energy of each particle against VisitModel and VisitModelCell.
void compare_sw_visitors(const bool tilted, argtype sw_args) {
  Configuration config = mw_config(tilted);
  auto model = std::make_shared<StillingerWeber>(sw_args);
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  VisitModelCell cell(argtype({{"min_length", "max_cutoff"}}));
  cell.precompute(&config, config.get_model_params());
  VisitModelCellOptSW opt(argtype({{"min_length", "max_cutoff"},
                                   {"central_sums", "false"}}));
  opt.precompute(&config, config.get_model_params());
  int num_three_body = 0;
  for (int part = 0; part < config.num_particles(); ++part) {
    Select select;
    select.add_particle(config.particle(part), part);
    ref.compute(model.get(), config.model_params(), select, &config, 0);
    cell.compute(model.get(), config.model_params(), select, &config, 0);
    opt.compute(model.get(), config.model_params(), select, &config, 0);
    const double tolerance = 1e-12*std::max(1., std::abs(ref.energy()));
    EXPECT_NEAR(ref.energy(), cell.energy(), tolerance);
    EXPECT_NEAR(ref.energy(), opt.energy(), tolerance);
    if (std::abs(ref.energy()) > 1e-3) {
      ++num_three_body;
    }
  }
  EXPECT_GT(num_three_body, 100);

  // the entire configuration is given to VisitModelCell
  cell.compute(model.get(), config.model_params(), &config, 0);
  opt.compute(model.get(), config.model_params(), &config, 0);
  EXPECT_NE(0., cell.energy());
  EXPECT_EQ(cell.energy(), opt.energy());
  opt.check_unoptimized(model.get(), config.model_params(), &config, 0,
                        opt.energy(), 0., 11);
  EXPECT_EQ(cell.energy(), opt.energy());
  TRY(
    opt.check_unoptimized(model.get(), config.model_params(), &config, 0,
                          opt.energy()*(1. + 1e-6), 0., 11);
    CATCH_PHRASE("VisitModelCellOptSW");
  );

  // a serialized copy
  std::shared_ptr<VisitModel> opt2 =
    test_serialize<VisitModelCellOptSW, VisitModel>(opt);
  Select select;
  select.add_particle(config.particle(7), 7);
  ref.compute(model.get(), config.model_params(), select, &config, 0);
  opt2->compute(model.get(), config.model_params(), select, &config, 0);
  EXPECT_NEAR(ref.energy(), opt2->energy(),
              1e-12*std::max(1., std::abs(ref.energy())));
}

// Compare the energy of each particle against VisitModel.
void expect_same_energies(Configuration * config, StillingerWeber * model,
                          VisitModel * ref, VisitModelCellOptSW * opt) {
  int num_interacting = 0;
  for (const int part : config->selection_of_all().particle_indices()) {
    Select select;
    select.add_particle(config->select_particle(part), part);
    ref->compute(model, config->model_params(), select, config, 0);
    opt->compute(model, config->model_params(), select, config, 0);
    EXPECT_NEAR(ref->energy(), opt->energy(),
                1e-12*std::max(1., std::abs(ref->energy())));
    if (std::abs(ref->energy()) > 1e-3) {
      ++num_interacting;
    }
  }
  EXPECT_GT(num_interacting, 100);
}

// The sums over the neighbors of each site are computed in the first
// finalize and then updated as particles are moved, removed and added.
void compare_central_sums(const bool tilted, argtype sw_args) {
  Configuration config = mw_config(tilted);
  auto model = std::make_shared<StillingerWeber>(sw_args);
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  VisitModelCellOptSW opt(argtype({{"min_length", "max_cutoff"}}));
  opt.precompute(&config, config.get_model_params());
  EXPECT_FALSE(opt.is_central_sums_ready());
  expect_same_energies(&config, model.get(), &ref, &opt);
  EXPECT_FALSE(opt.is_central_sums_ready());
  {
    Select select;
    select.add_particle(config.particle(0), 0);
    opt.finalize(select, &config);
  }
  EXPECT_TRUE(opt.is_central_sums_ready());
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);

  RandomMT19937 random(argtype({{"seed", "789"}}));
  for (int trial = 0; trial < 60; ++trial) {
    const int part = random.uniform(0, config.num_particles() - 1);
    Select select;
    select.add_particle(config.particle(part), part);
    // small and large displacements
    Position displacement = config.domain().random_position(&random);
    if (trial % 2 == 0) {
      displacement.multiply(0.02);
    }
    std::vector<Position> old_particle;
    config.particles().site_positions(part, &old_particle);
    config.displace_particle(select, displacement);
    config.wrap_particle(part);

    // the new position, before the trial is accepted or rejected.
    ref.compute(model.get(), config.model_params(), select, &config, 0);
    opt.compute(model.get(), config.model_params(), select, &config, 0);
    EXPECT_NEAR(ref.energy(), opt.energy(),
                1e-12*std::max(1., std::abs(ref.energy())));
    if (trial % 3 == 0) {
      // rejected: return to exactly the old position without finalize.
      config.replace_position(select, old_particle);
    } else {
      opt.finalize(select, &config);
    }
    EXPECT_TRUE(opt.is_central_sums_ready());
    ref.compute(model.get(), config.model_params(), select, &config, 0);
    opt.compute(model.get(), config.model_params(), select, &config, 0);
    EXPECT_NEAR(ref.energy(), opt.energy(),
                1e-12*std::max(1., std::abs(ref.energy())));
  }
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // remove particles
  for (const int part : {3, 77, 149}) {
    Select select;
    select.add_particle(config.select_particle(part), part);
    select.set_trial_state(2);
    opt.finalize(select, &config);
    config.remove_particle(select);
  }
  EXPECT_EQ(147, config.num_particles());
  EXPECT_TRUE(opt.is_central_sums_ready());
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // add particles
  for (int add = 0; add < 5; ++add) {
    config.add_particle_of_type(0);
    const int part = config.selection_of_all().particle_indices().back();
    Select select;
    select.add_particle(config.select_particle(part), part);
    config.displace_particle(select, config.domain().random_position(&random));
    config.wrap_particle(part);
    select.set_trial_state(3);
    ref.compute(model.get(), config.model_params(), select, &config, 0);
    opt.compute(model.get(), config.model_params(), select, &config, 0);
    EXPECT_NEAR(ref.energy(), opt.energy(),
                1e-12*std::max(1., std::abs(ref.energy())));
    opt.finalize(select, &config);
  }
  EXPECT_EQ(152, config.num_particles());
  EXPECT_TRUE(opt.is_central_sums_ready());
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // a particle that moves without finalize is found from its revision, and
  // the cells and sums are made again.
  {
    Select select;
    select.add_particle(config.select_particle(5), 5);
    config.displace_particle(select, Position({0.1, 0., 0.}));
    opt.check(config);
    expect_same_energies(&config, model.get(), &ref, &opt);
    opt.check(config);
  }

  // A site that is not physical when the sums are made again (e.g., in a
  // trial) only delays the sums until it is physical again.
  {
    Select site;
    site.add_site(20, 0);
    config.set_selection_physical(site, false);
    expect_same_energies(&config, model.get(), &ref, &opt);
    EXPECT_FALSE(opt.is_central_sums_ready());
    config.set_selection_physical(site, true);
    Select select;
    select.add_particle(config.select_particle(21), 21);
    opt.finalize(select, &config);
    EXPECT_TRUE(opt.is_central_sums_ready());
    opt.check(config);
    expect_same_energies(&config, model.get(), &ref, &opt);
  }
}

void test_central_sums(const bool tilted) {
  compare_central_sums(tilted, argtype());
  compare_central_sums(tilted, {{"sw_table_size", "1e4"}});
}

TEST(VisitModelCellOptSW, central_sums_untilted) {
  test_central_sums(false);
}

TEST(VisitModelCellOptSW, central_sums_tilted) {
  test_central_sums(true);
}

// Changes of the Configuration without finalize (e.g., in an earlier stage of
// a trial, after synchronization by Prefetch, or by the user) are found from
// the revisions of the particles, and the cells and sums are made again.
void compare_sw_changes(const bool tilted, argtype sw_args,
                        const std::string central_sums) {
  Configuration config = mw_config(tilted);
  auto model = std::make_shared<StillingerWeber>(sw_args);
  model->precompute(&config, config.get_model_params());
  VisitModel ref;
  ref.precompute(&config, config.get_model_params());
  VisitModelCellOptSW opt(argtype({{"min_length", "max_cutoff"},
                                   {"central_sums", central_sums}}));
  opt.precompute(&config, config.get_model_params());
  auto one = [&](const int part) {
    Select select;
    select.add_particle(config.select_particle(part), part);
    return select;
  };
  auto expect_same = [&](const int part) {
    const Select select = one(part);
    ref.compute(model.get(), config.model_params(), select, &config, 0);
    opt.compute(model.get(), config.model_params(), select, &config, 0);
    EXPECT_NEAR(ref.energy(), opt.energy(),
                1e-12*std::max(1., std::abs(ref.energy())));
    EXPECT_FALSE(std::isnan(opt.energy()));
  };
  // place particle a at the position of particle b plus a displacement.
  auto place = [&](const int part_a, const int part_b,
                   const Position& displacement) {
    std::vector<Position> moved;
    config.particles().site_positions(part_a, &moved);
    config.select_site_position(part_b, 0, &moved[0]);
    moved[0].add(displacement);
    config.replace_position(one(part_a), moved);
  };
  expect_same_energies(&config, model.get(), &ref, &opt);
  opt.finalize(one(0), &config);
  EXPECT_EQ(central_sums == "true", opt.is_central_sums_ready());
  expect_same_energies(&config, model.get(), &ref, &opt);

  // Move a particle near another without finalize (sometimes with), and
  // compute both and a third.
  RandomMT19937 random(argtype({{"seed", "246"}}));
  for (int move = 0; move < 40; ++move) {
    const int part_a = random.uniform(0, 149);
    const int part_b = random.uniform(0, 149);
    if (part_a == part_b) {
      continue;
    }
    Position displacement(3);
    random.unit_sphere_surface(&displacement);
    displacement.multiply(2.2 + 0.6*random.uniform());
    place(part_a, part_b, displacement);
    config.wrap_particle(part_a);
    expect_same(part_b);
    expect_same(part_a);
    expect_same(random.uniform(0, 149));
    if (move % 3 == 0) {
      opt.finalize(one(part_a), &config);
    }
  }
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // A particle at exactly the position of another, and then elsewhere.
  place(7, 8, Position({0., 0., 0.}));
  expect_same(7);
  expect_same(8);
  EXPECT_GT(opt.energy(), 1e100);
  opt.finalize(one(7), &config);
  expect_same(8);
  place(7, 8, Position({3., 0., 0.}));
  config.wrap_particle(7);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // Remove, and add with the ghost, without finalize.
  config.remove_particle(one(10));
  expect_same_energies(&config, model.get(), &ref, &opt);
  config.add_particle_of_type(0);
  place(10, 11, Position({0., 2.6, 0.}));
  config.wrap_particle(10);
  expect_same_energies(&config, model.get(), &ref, &opt);

  // Change the Domain without change_volume.
  config.set_side_lengths(Position({18.5, 19.5, 20.5}));
  expect_same_energies(&config, model.get(), &ref, &opt);
  opt.check(config);

  // Change a parameter of the three-body term without precompute (the
  // tables of the model would not change).
  if (sw_args.count("sw_table_size") == 0) {
    config.set_model_param("gamma", 0, 1.25);
    expect_same_energies(&config, model.get(), &ref, &opt);
  }
  opt.finalize(one(12), &config);
  opt.check(config);
  expect_same_energies(&config, model.get(), &ref, &opt);
}

TEST(VisitModelCellOptSW, changes_without_finalize) {
  compare_sw_changes(true, {{"sw_table_size", "1e4"}}, "false");
}

TEST(VisitModelCellOptSW, changes_without_finalize_LONG) {
  for (const bool tilted : {false, true}) {
    for (const std::string central_sums : {"true", "false"}) {
      compare_sw_changes(tilted, argtype(), central_sums);
      compare_sw_changes(tilted, {{"sw_table_size", "1e4"}}, central_sums);
    }
  }
}

TEST(VisitModelCellOptSW, analytical) {
  compare_sw_visitors(false, argtype());
}

TEST(VisitModelCellOptSW, analytical_triclinic) {
  compare_sw_visitors(true, argtype());
}

TEST(VisitModelCellOptSW, table) {
  for (const bool tilted : {false, true}) {
    compare_sw_visitors(tilted, {{"sw_table_size", "1e4"}});
  }
}

// Grand canonical simulation of mW.
// CheckEnergy compares the optimized visitor against VisitModel.
void test_opt_sw(const std::vector<std::string>& central_sumss) {
  for (const std::string& central_sums : central_sumss) {
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "123"}}));
    mc.add(MakeConfiguration({{"cubic_side_length", "20"},
      {"particle_type", "mw:../plugin/many_body/particle/mw.txt"}}));
    mc.add(MakePotential({{"Model", "StillingerWeber"}}));
    mc.add_to_optimized(MakePotential({{"Model", "StillingerWeber"},
                                       {"VisitModel", "VisitModelCellOptSW"},
                                       {"central_sums", central_sums}}));
    mc.set(MakeThermoParams({{"beta", "0.4"}, {"chemical_potential", "-20."}}));
    mc.set(MakeMetropolis());
    mc.add(MakeTrialTranslate({{"weight", "1."}, {"tunable_param", "0.5"}}));
    mc.add(MakeTrialTransfer({{"particle_type", "mw"}, {"weight", "4."}}));
    mc.add(MakeCheckEnergy({{"trials_per_update", "100"},
                            {"decimal_places", "8"}}));
    mc.attempt(5e3);
    EXPECT_GT(mc.configuration().num_particles(), 10);
  }
}

TEST(MonteCarlo, opt_sw) {
  test_opt_sw({"false"});
}

TEST(MonteCarlo, opt_sw_LONG) {
  test_opt_sw({"true", "false"});
}

}  // namespace feasst
