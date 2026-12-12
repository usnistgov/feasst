#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "utils/include/io.h"
#include "math/include/constants.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "system/include/energy_map.h"
#include "system/include/dont_visit_model.h"
#include "system/include/lennard_jones.h"
#include "system/include/potential.h"
#include "system/include/system.h"
#include "system/include/thermo_params.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_cell.h"
#include "system/include/visit_model_cutoff_outer.h"
#include "system/include/visit_model_inner.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/metropolis.h"
#include "monte_carlo/include/monte_carlo.h"
#include "monte_carlo/include/trial_add.h"
#include "monte_carlo/include/trial_transfer.h"
#include "monte_carlo/include/trial_translate.h"
#include "monte_carlo/include/trial_volume.h"
#include "steppers/include/check_energy.h"
#include "patch/include/visit_model_inner_patch.h"
#include "chain/include/trial_grow.h"
#include "cluster/include/energy_map_neighbor.h"
#include "cluster/include/trial_rigid_cluster.h"

namespace feasst {

static double lj(const double distance) {
  return 4.*(std::pow(distance, -12) - std::pow(distance, -6));
}

static const EnergyMap& map_of(const System& system) {
  return system.potential(0).visit_model().inner().energy_map();
}

static std::unique_ptr<System> map_system(const std::string& map,
    const std::vector<std::vector<double> >& positions,
    const std::string& side_length = "12",
    const bool cells = false) {
  auto system = std::make_unique<System>();
  auto config = MakeConfiguration({{"cubic_side_length", side_length},
    {"particle_type", "../particle/lj.txt"},
    {"add_num_0_particles", str(static_cast<int>(positions.size()))}});
  config->update_positions(positions);
  system->add(config);
  argtype args = {{"Model", "LennardJones"}, {"EnergyMap", map}};
  if (cells) {
    args.insert({"VisitModel", "VisitModelCell"});
    args.insert({"min_length", "3"});
  }
  system->add(MakePotential(args));
  system->precompute();
  system->energy();
  return system;
}

// Select all sites of particles, for the new configuration of a move.
static Select moved(const std::vector<int>& particles, const System& system) {
  Select select;
  for (const int part : particles) {
    select.add_particle(system.configuration().select_particle(part), part);
  }
  select.set_trial_state(1);
  return select;
}

// Translate particles and compute the new energy, without finalize.
static double translate(const Select& select, const Position& displacement,
    System * system) {
  system->get_configuration()->displace_particles(select, displacement);
  return system->perturbed_energy(select);
}

static std::vector<int> neighbors(const System& system,
    const NeighborCriteria& criteria, const int part,
    const bool is_new = false) {
  Select neighs;
  map_of(system).neighbors(criteria, system.configuration(), part, 0, 0,
                           &neighs, is_new);
  return neighs.particle_indices();
}

typedef std::vector<int> ints;

// The energy of old configurations is obtained from the map.
TEST(EnergyMapNeighbor, restart) {
  auto system = map_system("EnergyMapNeighbor", {{0, 0, 0}, {1.2, 0, 0}});
  System restarted = test_serialize(*system);
  Select select = moved({1}, restarted);
  select.set_trial_state(2);
  EXPECT_NEAR(lj(1.2), restarted.perturbed_energy(select), 1e-12);
  restarted.finalize(select);
  EXPECT_NEAR(0., map_of(restarted).total_energy(), NEAR_ZERO);
  EXPECT_NEAR(0., map_of(restarted).energy(0, 0), NEAR_ZERO);
}

TEST(EnergyMapNeighbor, is_cluster_changed) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.5"}});
  // a cluster of the first two particles, and a third beyond the cutoff.
  auto system = map_system("EnergyMapNeighbor",
                           {{0, 0, 0}, {1.2, 0, 0}, {5, 0, 0}});
  const Configuration& config = system->configuration();
  const Select cluster = moved({0, 1}, *system);
  // gain an interaction that does not satisfy the criteria
  translate(cluster, Position({1.5, 0, 0}), system.get());
  EXPECT_FALSE(map_of(*system).is_cluster_changed(*criteria, cluster, config));
  system->finalize(cluster);
  // lose an interaction that does not satisfy the criteria
  translate(cluster, Position({-1.5, 0, 0}), system.get());
  EXPECT_FALSE(map_of(*system).is_cluster_changed(*criteria, cluster, config));
  system->finalize(cluster);
  // gain a neighbor
  translate(cluster, Position({2.6, 0, 0}), system.get());
  EXPECT_TRUE(map_of(*system).is_cluster_changed(*criteria, cluster, config));
  system->finalize(cluster);
  // lose a neighbor, while other interactions remain, and then without any
  translate(cluster, Position({-1., 0, 0}), system.get());
  EXPECT_TRUE(map_of(*system).is_cluster_changed(*criteria, cluster, config));
  system->revert(cluster);
  translate(cluster, Position({1., 0, 0}), system.get());
  system->revert(cluster);
  const Select one = moved({2}, *system);
  translate(one, Position({0, 6, 0}), system.get());
  EXPECT_TRUE(map_of(*system).is_cluster_changed(*criteria, one, config));
}

// Neighbors before finalize, as used by AVB.
TEST(EnergyMapNeighbor, new_neighbors) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.5"}});
  auto system = map_system("EnergyMapNeighbor", {{0, 0, 0}, {5, 0, 0}});
  const Select select = moved({1}, *system);
  translate(select, Position({-3.8, 0, 0}), system.get());
  EXPECT_EQ(ints({}), neighbors(*system, *criteria, 0));
  EXPECT_EQ(ints({0}), neighbors(*system, *criteria, 1, true));
  EXPECT_EQ(ints({1}), neighbors(*system, *criteria, 0, true));
  system->finalize(select);
  EXPECT_EQ(ints({1}), neighbors(*system, *criteria, 0));
  EXPECT_EQ(ints({}), neighbors(*system, *criteria, 0, true));
}

// Neighbors may be defined by distance only.
TEST(EnergyMapNeighbor, zero_energy) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.5"}});
  auto system = std::make_unique<System>();
  auto config = MakeConfiguration({{"cubic_side_length", "12"},
    {"particle_type", "../particle/lj.txt"},
    {"add_num_0_particles", "2"}});
  config->set_model_param("epsilon", 0, 0.);
  config->update_positions({{0, 0, 0}, {1.2, 0, 0}});
  system->add(config);
  system->add(MakePotential({{"Model", "LennardJones"},
                             {"EnergyMap", "EnergyMapNeighbor"}}));
  system->precompute();
  EXPECT_EQ(0., system->energy());
  EXPECT_EQ(ints({1}), neighbors(*system, *criteria, 0));
}

// Pairs that are not in neighboring cells are not computed.
TEST(EnergyMapNeighbor, cells) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.5"}});
  for (const std::string map : {"EnergyMapNeighbor", "EnergyMapAll"}) {
    auto system = map_system(map, {{0, 0, 0}, {1.2, 0, 0}}, "15", true);
    EXPECT_EQ(ints({1}), neighbors(*system, *criteria, 0));
    const Select select = moved({1}, *system);
    translate(select, Position({6, 0, 0}), system.get());
    system->finalize(select);
    EXPECT_EQ(ints({}), neighbors(*system, *criteria, 0));
    EXPECT_NEAR(0., map_of(*system).total_energy(), NEAR_ZERO);
  }
}

// Unwrap a cluster of dimers that spans the periodic boundary.
TEST(EnergyMapNeighbor, select_cluster_wrapped) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.3"}});
  System system;
  auto config = MakeConfiguration({{"cubic_side_length", "12"},
    {"particle_type", "dimer:../particle/dimer.txt"},
    {"add_num_dimer_particles", "2"}});
  config->update_positions({{5.5, 0, 0}, {6.5, 0, 0},
                            {-4.3, 0, 0}, {-3.3, 0, 0}});
  system.add(config);
  system.add(MakePotential({{"Model", "LennardJones"},
                            {"EnergyMap", "EnergyMapNeighbor"}}));
  system.precompute();
  system.energy();
  auto distance = [&](const int node) {
    Select cluster;
    const Position origin(3);
    cluster.add_particle(system.configuration().select_particle(node), node);
    cluster.load_positions_of_last(system.configuration().particles(), origin);
    map_of(system).select_cluster(*criteria, system.configuration(), node,
                                  &cluster, origin);
    EXPECT_EQ(2, cluster.num_particles());
    // the last site of the first dimer and the first site of the second
    const int first = node == 0 ? 0 : 1;
    Position relative = cluster.site_positions()[first][1];
    relative.subtract(cluster.site_positions()[1 - first][0]);
    return relative.distance();
  };
  EXPECT_NEAR(1.2, distance(0), 1e-12);
  EXPECT_NEAR(1.2, distance(1), 1e-12);

  // Regrow the first site to be outside of the domain, without wrapping.
  Select site;
  site.add_site(0, 0);
  site.set_trial_state(1);
  Select regrow(site, system.configuration().particles());
  regrow.load_positions(system.configuration().particles());
  regrow.set_site_position(0, 0, Position({6.5, 1, 0}));
  regrow.set_trial_state(1);
  system.get_configuration()->update_positions(regrow);
  system.perturbed_energy(regrow);
  system.finalize(regrow);
  EXPECT_NEAR(1.2, distance(0), 1e-12);

  // A rejected trial of the entire particle wraps the original positions.
  Select original = moved({0}, system);
  original.load_positions(system.configuration().particles());
  translate(original, Position({0, 3, 0}), &system);
  system.get_configuration()->update_positions(original);
  system.revert(original);
  EXPECT_NEAR(1.2, distance(0), 1e-12);
  EXPECT_NEAR(1.2, distance(1), 1e-12);
}

// The map would contain the interactions of steps that are not chosen.
TEST(EnergyMapNeighbor, multiple_steps_require_reference) {
  TRY(
    MonteCarlo mc;
    mc.add(MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "lj:../particle/lj.txt"}}));
    mc.add(MakePotential({{"Model", "LennardJones"},
                          {"EnergyMap", "EnergyMapNeighbor"}}));
    mc.set(MakeThermoParams({{"beta", "1"}, {"chemical_potential", "1"}}));
    mc.set(MakeMetropolis());
    mc.add(MakeTrialAdd({{"particle_type", "lj"}, {"num_steps", "4"}}));
    CATCH_PHRASE("EnergyMap requires a reference potential");
  );
}

// Particle types with different numbers of sites, and site index arguments
// that are not in all of them.
TEST(EnergyMapNeighbor, mixture) {
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.3"}});
  System system;
  auto config = MakeConfiguration({{"cubic_side_length", "12"},
    {"particle_type", "lj:../particle/lj.txt,dimer:../particle/dimer.txt"},
    {"add_num_lj_particles", "2"}, {"add_num_dimer_particles", "1"}});
  config->update_positions({{0, 0, 0}, {5, 5, 5}, {-2.2, 0, 0}, {-1.2, 0, 0}});
  system.add(config);
  system.add(MakePotential({{"Model", "LennardJones"},
                            {"EnergyMap", "EnergyMapNeighbor"}}));
  system.precompute();
  EXPECT_NEAR(lj(1.2) + lj(2.2), system.energy(), 1e-12);
  const EnergyMap& map = map_of(system);
  map.check(system.configuration());
  Select neighs;
  map.neighbors(*criteria, system.configuration(), 0, 0, 0, &neighs);
  EXPECT_EQ(0, neighs.num_particles());
  map.neighbors(*criteria, system.configuration(), 0, 0, 1, &neighs);
  EXPECT_EQ(ints({2}), neighs.particle_indices());
  EXPECT_NEAR(lj(1.2), map.energy(2, 1), 1e-12);
}

TEST(EnergyMapNeighbor, synchronize) {
  auto system = map_system("EnergyMapNeighbor",
                           {{0, 0, 0}, {1.2, 0, 0}, {0, 1.3, 0}});
  System other = test_serialize(*system);
  const Select select = moved({1}, *system);
  translate(select, Position({0, 1.2, 0}), system.get());
  system->finalize(select);
  TRY(
    map_of(*system).is_equal(map_of(other));
    CATCH_PHRASE("particle 0 site 0");
  );
  other.synchronize_(*system, {std::make_shared<Select>(select)});
  map_of(*system).is_equal(map_of(other));
  map_of(other).check(other.configuration());
}

// References are not computed by every trial.
TEST(EnergyMapNeighbor, not_in_reference) {
  auto system = map_system("EnergyMapNeighbor", {{0, 0, 0}});
  TRY(
    system->add_to_reference(MakePotential({{"Model", "LennardJones"},
                                            {"EnergyMap", "EnergyMapNeighbor"}}));
    CATCH_PHRASE("RefPotential cannot have an EnergyMap");
  );
  system->add_to_reference(MakePotential({{"Model", "LennardJones"}}));
  TRY(
    MakeNeighborCriteria({{"ref", "0"}});
    CATCH_PHRASE("ref");
  );
}

// The optimized loops only use the VisitModelInner base class.
class UnoptimizedInner : public VisitModelInner {
 public:
  explicit UnoptimizedInner(std::shared_ptr<EnergyMap> map)
    : VisitModelInner(map) {}
};

// The optimized loops give the same map as VisitModelInner::compute.
TEST(EnergyMapNeighbor, optimized) {
  auto serialized = [](const VisitModel& visit) {
    std::stringstream ss;
    visit.inner().energy_map().serialize(ss);
    return ss.str();
  };
  for (const std::string tilt : {"0", "2"}) {
    auto config = MakeConfiguration({{"cubic_side_length", "21"},
      {"xy", tilt}, {"xz", tilt}, {"yz", tilt}, {"cutoff", "5"},
      {"particle_type", "spce:../particle/spce_new.txt"},
      {"add_num_spce_particles", "20"}});
    config->add(MakeNeighborCriteria({{"maximum_distance", "4"}}));
    for (int part = 0; part < config->num_particles(); ++part) {
      Select select;
      select.add_particle(config->particle(part), part);
      config->displace_particle(select, Position({3.5*(part % 4),
        3.5*((part/4) % 4), 3.5*(part/16)}));
    }
    ModelParams * params = config->get_model_params();
    LennardJones model;
    model.precompute(config.get(), params);
    for (const std::string map : {"EnergyMapNeighbor",
                                  "EnergyMapNeighborCriteria"}) {
      for (const std::string name : {"VisitModel", "VisitModelCutoffOuter",
                                     "VisitModelCell"}) {
        std::vector<std::shared_ptr<VisitModel> > visits;
        for (const bool is_optimized : {true, false}) {
          argtype args, visit_args;
          if (name == "VisitModelCell") visit_args = {{"min_length", "max_cutoff"}};
          auto visit = VisitModel().factory(name, &visit_args);
          std::shared_ptr<EnergyMap> emap = EnergyMap::factory(map, &args);
          if (is_optimized) {
            visit->set_inner(std::make_shared<VisitModelInner>(emap));
          } else {
            visit->set_inner(std::make_shared<UnoptimizedInner>(emap));
          }
          visit->precompute(config.get(), params);
          visit->compute(&model, *params, config.get(), 0);
          visit->finalize(config->selection_of_all(), config.get());
          visits.push_back(visit);
        }
        auto compare = [&]() {
          EXPECT_NEAR(visits[0]->energy(), visits[1]->energy(), 1e-10);
          const EnergyMap& map0 = visits[0]->inner().energy_map();
          EXPECT_NE(0., map0.total_energy());
          map0.check(*config);
          map0.is_equal(visits[1]->inner().energy_map());
        };
        compare();
        // one particle, and then more than one
        for (const std::vector<int>& parts : {ints({5}), ints({5, 6, 17})}) {
          Select select;
          for (const int part : parts) {
            select.add_particle(config->select_particle(part), part);
          }
          // the old configuration is not added to the map
          select.set_trial_state(0);
          for (auto visit : visits) {
            const std::string before = serialized(*visit);
            visit->compute(&model, *params, select, config.get(), 0);
            EXPECT_EQ(before, serialized(*visit));
          }
          EXPECT_NEAR(visits[0]->energy(), visits[1]->energy(), 1e-10);
          select.set_trial_state(1);
          config->displace_particles(select, Position({0.3, -0.2, 0.1}));
          for (auto visit : visits) {
            const std::string before = serialized(*visit);
            visit->compute(&model, *params, select, config.get(), 0);
            EXPECT_NE(before, serialized(*visit));
            visit->finalize(select, config.get());
          }
          compare();
        }
        // all particles, as in a change of volume
        Select all = config->selection_of_all();
        all.set_trial_state(4);
        for (auto visit : visits) {
          visit->compute(&model, *params, all, config.get(), 0);
          visit->finalize(all, config.get());
        }
        compare();
      }
    }
  }
}

// The energy of a pair of sites is the sum over all of their patches.
TEST(EnergyMapNeighbor, multiple_patches) {
  for (const std::string name : {"EnergyMapNeighbor",
                                 "EnergyMapNeighborCriteria"}) {
    System system;
    auto config = MakeConfiguration({{"cubic_side_length", "12"},
      {"particle_type", "../plugin/patch/particle/two_patch_linear.txt"},
      {"add_num_0_particles", "2"}, {"group", "centers"},
      {"centers_site_type", "C"}});
    // all patches interact
    config->set_model_param("patch_angle", 1, 180.);
    config->update_positions({{0, 0, 0}, {1, 0, 0}, {-1, 0, 0},
                              {1.2, 0, 0}, {2.2, 0, 0}, {0.2, 0, 0}});
    config->add(MakeNeighborCriteria({{"energy_maximum", "-0.5"}}));
    system.add(config);
    system.add(MakePotential({{"Model", "SquareWell"}, {"EnergyMap", name},
      {"VisitModelInner", "VisitModelInnerPatch"}, {"group", "centers"}}));
    system.precompute();
    const double energy = system.energy();
    EXPECT_NEAR(-4., energy, 1e-12);
    EXPECT_NEAR(energy, map_of(system).total_energy(), 1e-12);
    // computing the same configuration again does not change the map
    system.perturbed_energy(moved({0}, system));
    system.perturbed_energy(moved({0}, system));
    system.finalize(moved({0}, system));
    EXPECT_NEAR(energy, map_of(system).total_energy(), 1e-12);
  }
}

// Compare with a loop over all pairs.
static void check_all_pairs(const MonteCarlo& mc) {
  const Configuration& config = mc.configuration();
  const EnergyMap& map = map_of(mc.system());
  map.check(config);
  ASSERT(std::abs(mc.criteria().current_energy() - map.total_energy()) < 1e-8,
    "energy " << mc.criteria().current_energy() << " != "
    << map.total_energy());
  auto criteria = MakeNeighborCriteria({{"maximum_distance", "1.7"}});
  const std::vector<int>& parts = config.selection_of_all().particle_indices();
  Position pos1, pos2, relative(3), pbc(3);
  double squared_distance;
  for (const int part1 : parts) {
    for (int site1 = 0; site1 < 2; ++site1) {
      for (int site2 = 0; site2 < 2; ++site2) {
        std::vector<int> expected;
        for (const int part2 : parts) {
          if (part1 == part2) continue;
          config.select_site_position(part1, site1, &pos1);
          config.select_site_position(part2, site2, &pos2);
          config.domain().wrap_opt(pos1, pos2, &relative, &pbc,
                                   &squared_distance);
          if (squared_distance < 1.7*1.7) expected.push_back(part2);
        }
        std::sort(expected.begin(), expected.end());
        Select neighs;
        map.neighbors(*criteria, config, part1, site1, site2, &neighs);
        ASSERT(neighs.particle_indices() == expected, "particle " << part1
          << " sites " << site1 << " " << site2 << ": "
          << feasst_str(neighs.particle_indices()) << " != "
          << feasst_str(expected));
      }
    }
  }
}

// Dimers with insertions, deletions, regrowth, volume changes and clusters.
TEST(EnergyMapNeighbor, trials) {
  for (const std::string visit : {"VisitModel", "VisitModelCell"}) {
    MonteCarlo mc;
    mc.set(MakeRandomMT19937({{"seed", "123"}}));
    mc.add(MakeConfiguration({{"cubic_side_length", visit == "VisitModel" ? "8" : "12"},
      {"particle_type", "dimer:../particle/dimer.txt"}}));
    argtype args = {{"Model", "LennardJones"}, {"VisitModel", visit},
                    {"EnergyMap", "EnergyMapNeighbor"}};
    if (visit == "VisitModelCell") args.insert({"min_length", "max_cutoff"});
    mc.add(MakePotential(args));
    mc.add(MakeNeighborCriteria({{"maximum_distance", "1.3"}}));
    mc.add_to_reference(MakePotential(MakeDontVisitModel()));
    mc.set(MakeThermoParams({{"beta", "0.7"}, {"chemical_potential", "0"},
                             {"pressure", "0.1"}}));
    mc.set(MakeMetropolis());
    mc.add(MakeTrialTranslate({{"tunable_param", "2"}}));
    mc.add(MakeTrialTransfer({{"particle_type", "dimer"}, {"weight", "4"}}));
    for (const std::string site : {"D1", "D2"}) {
      mc.add(MakeTrialGrow({{{"particle_type", "dimer"}, {"bond", "true"},
        {"mobile_site", site}, {"anchor_site", site == "D1" ? "D2" : "D1"},
        {"num_steps", "3"}, {"reference_index", "0"}}}));
    }
    mc.add(MakeTrialRigidCluster({{"neighbor_index", "0"}}));
    if (visit == "VisitModel") {
      mc.add(MakeTrialVolume({{"tunable_param", "0.01"}, {"weight", "0.2"}}));
    }
    mc.add(MakeCheckEnergy({{"trials_per_update", "20"},
                            {"decimal_places", "6"}}));
    for (int repeat = 0; repeat < 30; ++repeat) {
      mc.attempt(10);
      check_all_pairs(mc);
    }
    EXPECT_GT(mc.configuration().num_particles(), 5);
    auto mc2 = test_serialize_unique(mc);
    for (int repeat = 0; repeat < 5; ++repeat) {
      mc2->attempt(10);
      check_all_pairs(*mc2);
    }
  }
}

}  // namespace feasst
