#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "math/include/random_mt19937.h"
#include "math/include/constants.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/neighbor_criteria.h"
#include "system/include/system.h"
#include "system/include/visit_model_inner.h"
#include "system/include/potential.h"
#include "system/include/visit_model_cell.h"
#include "system/include/lennard_jones.h"
#include "cluster/include/energy_map_neighbor.h"
#include "cluster/include/select_particle_avb.h"
#include "cluster/include/perturb_add_avb.h"

namespace feasst {

TEST(PerturbMoveAVB, move) {
  for (std::string mol : {"lj", "spce"}) {
    INFO(mol);
    System system;
    {
      if (mol == "lj") {
        auto config = MakeConfiguration({{"cubic_side_length", "8"},
          {"particle_type", "../particle/lj.txt"},
          {"add_num_0_particles", "2"}});
        config->update_positions({{0, 0, 0}, {1.5, 0, 0}});
        system.add(config);
      } else if (mol == "spce") {
        auto config = MakeConfiguration({{"cubic_side_length", "20"},
          {"particle_type", "../plugin/cluster/test/data/spce_no_bonds.txt"},
          {"add_num_0_particles", "2"}});
        config->update_positions({{0, 0, 0}, {1, 0, 0}, {-0.333313247568237, 0.942816142731718, 0},
                                 {4, 0, 0}, {4+1, 0, 0}, {4+-0.333313247568237, 0.942816142731718, 0}});
        system.add(config);
      }
    }
    const Configuration& config = system.configuration();
    system.add(MakePotential(MakeLennardJones(),
                         MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
    system.energy();

    auto ran = MakeRandomMT19937();
    // ran = MakeRandomMT19937({{"seed", "default"}});

    double max_dist;
    if (mol == "lj") {
      max_dist = 2;
      system.add(MakeNeighborCriteria({{"maximum_distance", str(max_dist)}}));
    } else if (mol == "spce") {
      max_dist = 5;
      system.add(MakeNeighborCriteria({{"maximum_distance", str(max_dist)},
        {"site_type0", "O"}, {"site_type1", "O"}}));
    }
    SelectParticleAVB sel_in(
      {{"grand_canonical", "false"},
       {"neighbor_index", "0"},
       {"particle_type", "0"},
       {"inside", "true"}});
    sel_in.precompute(&system);
    auto sel_in2 = test_serialize(sel_in);

    PerturbMoveAVB mv_out({{"neighbor_index", "0"}, {"inside", "false"}});
    mv_out.precompute(&sel_in2, &system);
    auto mv_out2 = test_serialize(mv_out);

    EXPECT_FALSE(sel_in2.is_ghost());
    EXPECT_TRUE(sel_in2.sel(&system, ran.get()));
    DEBUG(sel_in2.mobile().str());

    DEBUG("b4 in->out");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));
    mv_out2.perturb(&system, &sel_in2, ran.get());
    DEBUG("perturb in->out");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));
    mv_out2.revert(&system);
    DEBUG("revert in->out");
    EXPECT_NEAR(config.site_coord(0, 0, 0), 0, NEAR_ZERO);
    if (mol == "lj") {
      EXPECT_NEAR(config.site_coord(1, 0, 0), 1.5, NEAR_ZERO);
    } else if (mol == "spce") {
      EXPECT_NEAR(config.site_coord(1, 0, 0), 4, NEAR_ZERO);
    }
    EXPECT_TRUE(sel_in2.sel(&system, ran.get()));
    DEBUG(sel_in2.mobile().str());
    mv_out2.perturb(&system, &sel_in2, ran.get());
    mv_out2.finalize(&system);
    system.energy();
    DEBUG("af in->out");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));

    Position rel, anchor;
    config.site_position(sel_in2.mobile().particle_index(0), 0, &rel);
    config.site_position(sel_in2.anchor().particle_index(0), 0, &anchor);
    rel.subtract(anchor);
    EXPECT_FALSE(system.get_neighbor_criteria(0, 0)->is_position_accepted(rel, config.domain()));

    SelectParticleAVB sel_out(
      {{"grand_canonical", "false"},
       {"neighbor_index", "0"},
       {"particle_type", "0"},
       {"inside", "false"}});
    sel_out.precompute(&system);
    auto sel_out2 = test_serialize(sel_out);

    PerturbMoveAVB mv_in({{"neighbor_index", "0"}, {"inside", "true"}});
    mv_in.precompute(&sel_out2, &system);
    auto mv_in2 = test_serialize(mv_in);

    EXPECT_FALSE(sel_out2.is_ghost());
    EXPECT_TRUE(sel_out2.sel(&system, ran.get()));
    DEBUG(sel_out2.mobile().str());

    DEBUG("b4 out->in");
    const double b4pos = config.site_coord(0, 0, 0);
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));
    mv_in2.perturb(&system, &sel_out2, ran.get());
    DEBUG("b4 revert out->in");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));
    mv_in2.revert(&system);
    DEBUG("af revert out->in");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));
    EXPECT_NEAR(config.site_coord(0, 0, 0), b4pos, NEAR_ZERO);
    EXPECT_TRUE(sel_out2.sel(&system, ran.get()));
    DEBUG(sel_out2.mobile().str());
    mv_in2.perturb(&system, &sel_out2, ran.get());
    mv_in2.finalize(&system);
    DEBUG("af out->in");
    DEBUG(config.site_position_str(0, 0));
    DEBUG(config.site_position_str(1, 0));

    config.site_position(sel_out2.mobile().particle_index(0), 0, &rel);
    config.site_position(sel_out2.anchor().particle_index(0), 0, &anchor);
    rel.subtract(anchor);
    EXPECT_TRUE(system.get_neighbor_criteria(0, 0)->is_position_accepted(rel, config.domain()));
  }
}

// The AVB site is placed relative to the AV, and the particle remains rigid.
TEST(PerturbMoveAVB, not_first_site) {
  System system;
  {
    auto config = MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "../particle/dimer.txt"},
      {"add_num_0_particles", "2"}});
    config->update_positions({{0, 0, 0}, {1, 0, 0}, {0, 1.2, 0}, {1, 1.2, 0}});
    system.add(config);
  }
  const Configuration& config = system.configuration();
  system.add(MakePotential(MakeLennardJones(),
    MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  system.energy();
  system.add(MakeNeighborCriteria({{"maximum_distance", "1.5"}}));
  auto ran = MakeRandomMT19937();
  Position mobile, other;
  for (const bool out_to_in : {false, true}) {
    SelectParticleAVB sel({{"grand_canonical", "false"},
      {"particle_type", "0"}, {"site", "D2"}, {"target_site", "D2"},
      {"inside", out_to_in ? "false" : "true"}});
    sel.precompute(&system);
    PerturbMoveAVB move(argtype({{"inside", out_to_in ? "true" : "false"}}));
    move.precompute(&sel, &system);
    for (const bool revert : {true, false}) {
      EXPECT_TRUE(sel.sel(&system, ran.get()));
      EXPECT_EQ(2, sel.mobile().num_sites());
      EXPECT_EQ(1, sel.pivot_index());
      const int part = sel.mobile().particle_index(0);
      config.select_site_position(part, 1, &mobile);
      const Position original = mobile;
      move.perturb(&system, &sel, ran.get());
      config.select_site_position(part, 1, &mobile);
      config.select_site_position(part, 0, &other);
      other.subtract(mobile);
      EXPECT_NEAR(1., other.distance(), 1e-12);
      mobile.subtract(sel.anchor_position(0, 0, system));
      EXPECT_EQ(out_to_in, system.get_neighbor_criteria(0, 0)->is_position_accepted(
        mobile, config.domain()));
      if (revert) {
        move.revert(&system);
        config.select_site_position(part, 1, &mobile);
        EXPECT_TRUE(original.is_equal(mobile));
      } else {
        move.finalize(&system);
        system.energy();
      }
    }
  }
}

TEST(PerturbMoveAVB, AVB4) {
  System system;
  {
    auto config = MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "../particle/lj.txt"},
      {"add_num_0_particles", "3"}});
    config->update_positions({{0, 0, 0},
                             {1.5, 0, 0},
                             {-3, 0, 0},
                             });
    system.add(config);
  }
  const Configuration& config = system.configuration();
  system.add(MakePotential(MakeLennardJones(),
                       MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  system.energy();

  auto ran = MakeRandomMT19937();
  //ran = MakeRandomMT19937({{"seed", "1580154124"}});
  //ran = MakeRandomMT19937({{"seed", "1588085108"}});

  const double max_dist = 2;
  system.add(MakeNeighborCriteria({{"maximum_distance", str(max_dist)}}));

  SelectParticleAVB sel_in(
    {{"grand_canonical", "false"},
     {"neighbor_index", "0"},
     {"particle_type", "0"},
     {"inside", "true"},
     {"second_target", "true"}});
  sel_in.precompute(&system);
  auto sel_in2 = test_serialize(sel_in);

  PerturbMoveAVB mv_in({{"neighbor_index", "0"}, {"inside", "true"}});
  mv_in.precompute(&sel_in2, &system);
  auto mv_in2 = test_serialize(mv_in);

  EXPECT_FALSE(sel_in2.is_ghost());
  const bool found = sel_in2.sel(&system, ran.get());
  if (!found) {
    const int mobile = sel_in2.mobile().particle_index(0);
    EXPECT_TRUE(mobile == 0 || mobile == 1);
    return;
  }
  DEBUG(sel_in2.mobile().str());

  DEBUG("b4");
  DEBUG(config.site_position_str(0, 0));
  DEBUG(config.site_position_str(1, 0));
  DEBUG(config.site_position_str(2, 0));
  mv_in2.perturb(&system, &sel_in2, ran.get());
  mv_in2.finalize(&system);
  system.energy();
  DEBUG("af");
  DEBUG(config.site_position_str(0, 0));
  DEBUG(config.site_position_str(1, 0));
  DEBUG(config.site_position_str(2, 0));
}

}  // namespace feasst
