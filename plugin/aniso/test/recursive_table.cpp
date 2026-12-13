#include <fstream>
#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "math/include/constants.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/monte_carlo.h"
#include "aniso/include/recursive_table.h"

namespace feasst {

TEST(RecursiveTable, serialize) {
  //auto config = MakeConfiguration({{"particle_type", "atom:../particle/atom_new.txt"}});
  //const std::string table_file = "A_A:../plugin/aniso/test/data/dat_sqw_3rel_2z.txt";
  //auto vis = std::make_shared<RecursiveTable>(argtype({{"input_file", table_file}}));
  //vis->precompute(config.get());
  auto vis = std::make_shared<RecursiveTable>();
  auto vis2 = test_serialize(*vis);
}

// Overriding a model parameter in Potential must be the same as in
// Configuration. Place the particles beyond the cutoff in the particle files,
// but within the cutoff of the table.
TEST(RecursiveTable, potential_model_param_override) {
  RecursiveTable table;
  table.contact1d_ = {{RecursiveTable1D({{"num", "2"}, {"default_value", "1"}})}};
  table.cutoff1d_ = {{RecursiveTable1D({{"num", "2"}, {"default_value", "5"}})}};
  table.energy2d_ = {{RecursiveTable2D({{"num0", "2"}, {"num1", "2"}, {"default_value", "-1"}})}};
  {
    std::ofstream file("tmp/recursive_table_override.txt");
    table.serialize(file);
    std::ofstream xyz("tmp/recursive_table_override.xyz");
    xyz << "2\n-1 30 30\n0 0 0\n1 4 0\n";
  }
  auto energy = [](const argtype& config_args, const argtype& potential_args) {
    argtype config = {{"side_length", "30,30"},
      {"particle_type", "t1:../plugin/aniso/particle/aniso_tabular2d.txt,t2:../particle/hard_circle.txt"},
      {"add_num_t1_particles", "1"}, {"add_num_t2_particles", "1"},
      {"xyz_file", "tmp/recursive_table_override.xyz"}};
    config.insert(config_args.begin(), config_args.end());
    argtype potential = {{"Model", "TwoBodyTable"},
      {"VisitModelInner", "RecursiveTable"},
      {"input_file", "0_H:tmp/recursive_table_override.txt"}};
    potential.insert(potential_args.begin(), potential_args.end());
    auto mc = MakeMonteCarlo({{
      {"Configuration", config},
      {"Potential", potential},
      {"ThermoParams", {{"beta", "1"}}},
      {"Metropolis", {{}}},
    }}, true);
    return mc->criteria().current_energy();
  };
  EXPECT_NEAR(energy({}, {}), -1, NEAR_ZERO);
  EXPECT_NEAR(energy({{"epsilon0_H", "2"}}, {}), -2, NEAR_ZERO);
  EXPECT_NEAR(energy({}, {{"epsilon0_H", "1"}}), -1, NEAR_ZERO);
  EXPECT_NEAR(energy({}, {{"epsilon0_H", "2"}}), -2, NEAR_ZERO);
}

}  // namespace feasst
