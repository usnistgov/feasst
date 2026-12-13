#include "utils/test/utils.h"
#include "utils/include/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "cluster/include/select_cluster.h"
#include "configuration/include/domain.h"
#include "configuration/include/configuration.h"
#include "configuration/include/select.h"
#include "configuration/include/neighbor_criteria.h"
#include "system/include/system.h"
#include "system/include/visit_model_cell.h"
#include "system/include/visit_model_inner.h"
#include "system/include/potential.h"
#include "system/include/thermo_params.h"
#include "math/include/random_mt19937.h"
#include "math/include/constants.h"
#include "system/include/lennard_jones.h"
#include "monte_carlo/include/perturb_translate.h"
#include "cluster/include/energy_map_neighbor.h"
#include "cluster/include/perturb_rotate_com.h"

namespace feasst {

inline double en_lj(const double dist) {
  return 4*(pow(dist, -12) - pow(dist, -6));
}

// The first particle is of the given type or group, but the cluster may have any.
TEST(SelectCluster, particle_type_or_group) {
  System sys;
  auto config = MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "a:../particle/lj.txt,b:../particle/lj.txt"},
    {"add_num_a_particles", "3"}, {"add_num_b_particles", "1"},
    {"group", "only_b"}, {"only_b_particle_type", "b"}});
  config->update_positions({{0, 0, 0}, {-1.25, 0, 0}, {3, 3, 3}, {3, 3, 1.75}});
  sys.add(config);
  sys.add(MakePotential(MakeLennardJones(),
                    MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  sys.energy();
  sys.add(MakeNeighborCriteria());
  auto ran = MakeRandomMT19937({{"seed", "123"}});
  for (const argtype& args : std::vector<argtype>({{{"particle_type", "b"}},
      {{"group", "only_b"}}, {{"group_index", "1"}}})) {
    SelectCluster select(args);
    select.precompute(&sys);
    for (int i = 0; i < 20; ++i) {
      ASSERT_TRUE(select.sel(&sys, ran.get()));
      ASSERT_EQ(2, select.mobile().num_particles());
      ASSERT_TRUE(find_in_list(3, select.mobile().particle_indices()));
      ASSERT_TRUE(find_in_list(2, select.mobile().particle_indices()));
      ASSERT_EQ(1., select.probability()) << args.begin()->first;
    }
  }
}

TEST(SelectCluster, serialize) {
  System sys;
  {
    auto config = MakeConfiguration({{"cubic_side_length", "8"},
      {"particle_type", "../particle/lj.txt"},
      {"add_num_0_particles", "3"}});
    config->update_positions({{0, 0, 0},
                             {-1.25, 0, 0},
                             {3, 3, 3}});
    sys.add(config);
  }
  sys.add(MakePotential(MakeLennardJones(),
                    MakeVisitModel(MakeVisitModelInner(MakeEnergyMapNeighbor()))));
  sys.energy();
  sys.add(MakeNeighborCriteria());
  SelectCluster add;
  add.precompute(&sys);

  // select all clusters
  { std::vector<Select> clusters = add.select_clusters(sys);
    EXPECT_EQ(2, static_cast<int>(clusters.size()));
    EXPECT_EQ(2, clusters[0].num_particles());
    EXPECT_EQ(1, clusters[1].num_particles());
    EXPECT_EQ(2, clusters[1].particle_index(0));
  }

  auto ran = MakeRandomMT19937();
  // ran = MakeRandomMT19937({{"seed", "1580154124"}});
  add.sel(&sys, ran.get());
  // DEBUG(add.mobile().str());

  if (add.mobile().num_particles() == 1) {
    EXPECT_EQ(2, add.mobile().particle_index(0));
  } else {
    EXPECT_EQ(2, add.mobile().num_particles());
    if (add.mobile().particle_index(0) == 0) {
      EXPECT_EQ(1, add.mobile().particle_index(1));
    } else {
      EXPECT_EQ(1, add.mobile().particle_index(0));
    }
    DEBUG(add.mobile().str());
    EXPECT_NEAR(en_lj(1.25), sys.perturbed_energy(add.mobile()), NEAR_ZERO);
  }

  SelectCluster add2 = test_serialize(add);

  PerturbTranslate trans;
  trans.perturb(&sys, &add, ran.get());
  if (add.mobile().num_particles() == 1) {
    DEBUG(sys.configuration().site_position_str(2, 0));
    EXPECT_NEAR(0, sys.perturbed_energy(add.mobile()), NEAR_ZERO);
  } else {
    DEBUG(sys.configuration().site_position_str(0, 0));
    DEBUG(sys.configuration().site_position_str(1, 0));
    EXPECT_NEAR(en_lj(1.25), sys.perturbed_energy(add.mobile()), NEAR_ZERO);
  }

  auto rotate = MakePerturbRotateCOM({{"tunable_param", "0.2"}});
  rotate->perturb(&sys, &add, ran.get());
  if (add.mobile().num_particles() == 1) {
    DEBUG(sys.configuration().site_position_str(2, 0));
    EXPECT_DOUBLE_EQ(0, sys.perturbed_energy(add.mobile()));
  } else {
    DEBUG(sys.configuration().site_position_str(0, 0));
    DEBUG(sys.configuration().site_position_str(1, 0));
    EXPECT_NEAR(en_lj(1.25), sys.perturbed_energy(add.mobile()), 1e-10);
  }
}

}  // namespace feasst
