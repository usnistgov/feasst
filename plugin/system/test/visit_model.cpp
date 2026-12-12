#include "utils/test/utils.h"
#include "math/include/random_mt19937.h"
#include "math/include/constants.h"
#include "configuration/include/domain.h"
#include "configuration/include/select.h"
#include "configuration/test/config_utils.h"
#include "system/include/lennard_jones.h"
#include "system/include/long_range_corrections.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_cell.h"
#include "system/include/visit_model_cutoff_outer.h"
#include "system/include/visit_model_inner.h"
#include "system/include/model_empty.h"
#include "system/include/model_two_body_factory.h"

namespace feasst {

double en_lj(const double pos) {
  return 4*(pow(pos, -12) - pow(pos, -6));
}

TEST(VisitModel, energy) {
  Configuration config = two_particle_configuration();
  const double pos = 1.25;
  EXPECT_EQ(config.site_coord(0, 0, 0), 0);
  EXPECT_EQ(config.site_coord(1, 0, 0), pos);
  LennardJones model;
  ModelParams * params = config.get_model_params();
  model.precompute(&config, params);
  VisitModel visit;
  visit.precompute(&config, params);
  visit.compute(&model, &config);
  EXPECT_NEAR(en_lj(pos), visit.energy(), NEAR_ZERO);

  // check PBCs
  Position position;
  config.site_position(1, 0, &position);
  position.set_coord(0, 4);

  std::vector<Position> particle;
  config.particles().site_positions(1, &particle);
  particle[0] = position;
  Select select;
  select.add_particle(config.select_particle(1), 1);
  config.replace_position(select, particle);
  config.site_position(0, 0, &position);
  EXPECT_EQ(3, position.size());
  EXPECT_EQ(0, config.site_coord(0, 0, 0));
  EXPECT_EQ(4, config.site_coord(1, 0, 0));
  model.compute(select, &config, &visit);
  EXPECT_NEAR(en_lj(2.), visit.energy(), NEAR_ZERO);
  Select select2;
  select2.add_particle(config.select_particle(0), 0);
  model.compute(select2, &config, &visit);
  EXPECT_NEAR(en_lj(2.), visit.energy(), NEAR_ZERO);

  // serialize
  auto visit2 = test_serialize<VisitModel, VisitModel>(visit);
  EXPECT_NEAR(en_lj(2.), visit2->energy(), NEAR_ZERO);
}

TEST(VisitModel, reference_config) {
  Configuration config = lj_sample4();
  LennardJones model;
  ModelParams * params = config.get_model_params();
  model.precompute(&config, params);
  VisitModel visit;
  visit.precompute(&config, params);
  model.compute(&config, &visit);
  const double en_lj_expect = -16.790321304625856;
  EXPECT_NEAR(en_lj_expect, visit.energy(), NEAR_ZERO);
  const double energy_prev = visit.energy();
  ModelEmpty empty;
  LongRangeCorrections lrc;
  lrc.precompute(&config, params);
  empty.compute(&config, &lrc);
  EXPECT_NEAR(-0.5451660014945704, lrc.energy(), NEAR_ZERO);
  visit.check_energy(&model, &config);

  // test factory double counts with two identical LJ models.
  auto factory = MakeModelTwoBodyFactory(MakeLennardJones(), MakeLennardJones());
  factory->precompute(&config, params);
  factory->compute(&config, &visit);
  EXPECT_NEAR(2.*energy_prev, visit.energy(), NEAR_ZERO);

  // Energy map is not used by default
  EXPECT_FALSE(visit.inner().is_energy_map());

  // Find energy of one particle
  Select one;
  one.add_particle(config.particle(0), 0);
  visit.compute(&model, one, &config);
  EXPECT_NEAR(-3.2639025245521616, visit.energy(), NEAR_ZERO);
}

// Each visitor agrees with the unoptimized loop, with and without a group.
TEST(VisitModel, check_unoptimized) {
  for (const std::string tilt : {"0", "2"}) {
    auto config = MakeConfiguration({{"cubic_side_length", "14"},
      {"xy", tilt}, {"xz", tilt}, {"yz", tilt}, {"cutoff", "3"},
      {"particle_type", "spce:../particle/spce_new.txt"},
      {"add_num_spce_particles", "40"}});
    config->add(MakeGroup({{"site_type", "O"}}));
    RandomMT19937 random(argtype({{"seed", "123"}}));
    for (int part = 0; part < config->num_particles(); ++part) {
      Select select;
      select.add_particle(config->particle(part), part);
      config->displace_particle(select,
        config->domain().random_position(&random));
    }
    ModelParams * params = config->get_model_params();
    LennardJones model;
    model.precompute(config.get(), params);
    for (const int group : {0, 1}) {
      std::vector<std::shared_ptr<VisitModel> > visitors = {
        std::make_shared<VisitModel>(),
        std::make_shared<VisitModelCutoffOuter>(),
        MakeVisitModelCell({{"min_length", "max_cutoff"},
                            {"cell_group_index", str(group)}})};
      for (std::shared_ptr<VisitModel> visit : visitors) {
        visit->precompute(config.get(), params);
        visit->compute(&model, *params, config.get(), group);
        const double energy = visit->energy();
        EXPECT_NE(0., energy);
        visit->check_unoptimized(&model, *params, config.get(), group, energy,
                                 1e-10, 12);
        visit->check_unoptimized(&model, *params, config.get(), group, energy,
                                 1e-12*std::abs(energy), -1);
        EXPECT_EQ(energy, visit->energy());
        EXPECT_EQ(energy, visit->inner().energy());
        TRY(
          visit->check_unoptimized(&model, *params, config.get(), group,
                                   energy*(1. + 1e-6), 1e-10, 8);
          CATCH_PHRASE("number of decimal places(8)");
        );
        TRY(
          visit->check_unoptimized(&model, *params, config.get(), group,
                                   energy*(1. + 1e-6), 1e-10, -1);
          CATCH_PHRASE("Unoptimized energy check failure");
        );
        EXPECT_EQ(energy, visit->energy());
      }
    }
    // visitors that do not compute all pairs are not tested.
    LongRangeCorrections lrc;
    lrc.check_unoptimized(&model, *params, config.get(), 0, 1e5, 1e-10, 8);
  }
}

// VisitPairs only optimizes the VisitModelInner base class.
class VisitModelInnerNotOptimized : public VisitModelInner {};

// The optimized pair loop is the same as VisitModelInner::compute for each type
// of Domain.
TEST(VisitModel, visit_pairs) {
  for (const std::string tilt : {"0", "2"}) {
    for (const std::string periodic : {"true", "false"}) {
      for (int dim = 0; dim < 3; ++dim) {
        std::vector<std::string> periodics(3, "true");
        periodics[dim] = periodic;
        auto config = MakeConfiguration({{"side_length", "8,9,10"},
          {"xy", tilt}, {"xz", tilt}, {"yz", tilt},
          {"periodic", periodics[0] + "," + periodics[1] + "," + periodics[2]},
          {"particle_type", "lj:../particle/lj_new.txt"},
          {"add_num_lj_particles", "40"}});
        EXPECT_EQ(config->domain().is_tilted(), tilt != "0");
        EXPECT_EQ(config->domain().periodic(dim), periodic == "true");
        RandomMT19937 random(argtype({{"seed", "123"}}));
        for (int part = 0; part < config->num_particles(); ++part) {
          Select select;
          select.add_particle(config->particle(part), part);
          config->displace_particle(select,
            config->domain().random_position(&random));
        }
        ModelParams * params = config->get_model_params();
        LennardJones model;
        model.precompute(config.get(), params);
        VisitModel optimized;
        VisitModel reference(std::make_shared<VisitModelInnerNotOptimized>());
        optimized.precompute(config.get(), params);
        reference.precompute(config.get(), params);
        optimized.compute(&model, config.get());
        reference.compute(&model, config.get());
        EXPECT_NE(reference.energy(), 0.);
        EXPECT_DOUBLE_EQ(reference.energy(), optimized.energy());
        for (int part = 0; part < config->num_particles(); ++part) {
          Select select;
          select.add_particle(config->particle(part), part);
          optimized.compute(&model, select, config.get());
          reference.compute(&model, select, config.get());
          EXPECT_DOUBLE_EQ(reference.energy(), optimized.energy());
        }
      }
    }
  }
}

}  // namespace feasst
