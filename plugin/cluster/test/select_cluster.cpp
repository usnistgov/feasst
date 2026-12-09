#include "utils/test/utils.h"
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
#include "cluster/include/energy_map_all.h"
#include "cluster/include/energy_map_neighbor.h"
#include "cluster/include/perturb_rotate_com.h"

namespace feasst {

inline double en_lj(const double dist) {
  return 4*(pow(dist, -12) - pow(dist, -6));
}

TEST(SelectCluster, serialize) {
  for (const std::string map_type : {"all"}) {
  // for (const std::string map_type : {"all", "neigh"}) {
    INFO(map_type);
    //MonteCarlo mc;
    //mc_lj(&mc);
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
    std::shared_ptr<EnergyMap> map;
    if (map_type == "all") {
      map = MakeEnergyMapAll();
    } else if (map_type == "neigh") {
      map = MakeEnergyMapNeighbor();
    }
    sys.add(MakePotential(MakeLennardJones(),
                      MakeVisitModel(MakeVisitModelInner(map))));
    sys.energy();
    sys.finalize();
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
      DEBUG(sys.configuration().site_position(2, 0).str());
      EXPECT_NEAR(0, sys.perturbed_energy(add.mobile()), NEAR_ZERO);
    } else {
      DEBUG(sys.configuration().site_position(0, 0).str());
      DEBUG(sys.configuration().site_position(1, 0).str());
      EXPECT_NEAR(en_lj(1.25), sys.perturbed_energy(add.mobile()), NEAR_ZERO);
    }

    auto rotate = MakePerturbRotateCOM({{"tunable_param", "0.2"}});
    rotate->perturb(&sys, &add, ran.get());
    if (add.mobile().num_particles() == 1) {
      DEBUG(sys.configuration().site_position(2, 0).str());
      EXPECT_DOUBLE_EQ(0, sys.perturbed_energy(add.mobile()));
    } else {
      DEBUG(sys.configuration().site_position(0, 0).str());
      DEBUG(sys.configuration().site_position(1, 0).str());
      EXPECT_NEAR(en_lj(1.25), sys.perturbed_energy(add.mobile()), 1e-10);
    }
  }
}

}  // namespace feasst
