#include "utils/test/utils.h"
#include <fstream>
#include "configuration/include/configuration.h"
#include "models/include/two_body_table.h"
#include "models/include/table_potential.h"

namespace feasst {

TEST(TablePotential, serialize) {
  auto config = MakeConfiguration({
    {"cubic_side_length", "8"},
    {"particle_type", "lj:../particle/lj_new.txt"},
    {"add_num_lj_particles", "2"}});
  config->update_positions({{0, 0, 0}, {2, 0, 0}});
  auto table = MakeTablePotential({{"table_file", "../plugin/models/test/data/lj_table.txt"}});
  table->precompute(config.get(), config->get_model_params());
  TablePotential table2 = test_serialize(*table);
  EXPECT_EQ(1, table2.energy_table().size());
  EXPECT_EQ(1, table2.energy_table()[0].size());
  EXPECT_NEAR(-0.0615234375, table2.energy(4, 0, 0, config->model_params()), 1e-8);
}

// The order of site types in the table may differ from the Configuration.
TEST(TablePotential, order_of_site_types) {
  auto config = MakeConfiguration({
    {"cubic_side_length", "8"},
    {"particle_type", "lj:../particle/lj_new.txt,atom:../particle/atom_new.txt"}});
  const std::vector<std::string> types = {"LJ,A", "A,LJ"};
  const std::vector<std::vector<std::string> > energies =
    {{"1", "5", "2"}, {"2", "5", "1"}};
  for (int order = 0; order < 2; ++order) {
    const std::string name = "tmp/table_order.txt";
    { std::ofstream file(name);
      file << "site_types=" << types[order] << std::endl;
      for (const std::string& en : energies[order]) {
        file << "inner=0.5" << std::endl
             << en << " " << en << " " << en << std::endl;
      }
    }
    auto table = MakeTablePotential({{"table_file", name}});
    table->precompute(config.get(), config->get_model_params());
    EXPECT_NEAR(1., table->energy(4, 0, 0, config->model_params()), 1e-12);
    EXPECT_NEAR(5., table->energy(4, 0, 1, config->model_params()), 1e-12);
    EXPECT_NEAR(5., table->energy(4, 1, 0, config->model_params()), 1e-12);
    EXPECT_NEAR(2., table->energy(4, 1, 1, config->model_params()), 1e-12);
  }
}

}  // namespace feasst
