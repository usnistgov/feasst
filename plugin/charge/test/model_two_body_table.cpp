#include "utils/test/utils.h"
#include "math/include/table.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "system/include/potential.h"
#include "system/include/model_two_body_table.h"
#include "system/include/lennard_jones.h"
#include "system/include/system.h"
#include "system/include/model_two_body_factory.h"
#include "charge/include/charge_screened.h"
#include "charge/include/coulomb.h"

namespace feasst {

TEST(ModelTwoBodyTable, rpm) {
  auto config = MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "rpm+:../plugin/charge/particle/rpm_plus.txt,rpm-:../plugin/charge/particle/rpm_minus.txt"},
    {"add_num_rpm+_particles", "1"},
    {"add_num_rpm-_particles", "1"}});
  config->update_positions({{0, 0, 0}, {0, 0, 2}});
  config->add_or_set_model_param("alpha", 0.2);
  auto model = MakeLennardJones();
  //auto model = MakeCoulomb();
  //auto model = MakeChargeScreened({{"table_size", "0"}});

  System no_table;
  no_table.add(config);
  no_table.add(MakePotential(model));
  no_table.precompute();

  System yes_table;
  yes_table.add(config);
  yes_table.add(MakePotential(model, {{"table_size", str(1e6)}}));
  yes_table.precompute();

  EXPECT_NEAR(no_table.energy(), yes_table.energy(), 1e-10);
}

// Cells and tables are not serialized, but rebuilt after deserialization.
TEST(ModelTwoBodyTable, restore_derived) {
  auto config = MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "rpm+:../plugin/charge/particle/rpm_plus.txt,rpm-:../plugin/charge/particle/rpm_minus.txt"},
    {"add_num_rpm+_particles", "2"},
    {"add_num_rpm-_particles", "2"}});
  config->update_positions({{0, 0, 0}, {0, 0, 2}, {1.5, 0, 0}, {5, 5, 5}});
  config->add_or_set_model_param("alpha", 0.2);
  System system;
  system.add(config);
  system.add(MakePotential({{"Model", "LennardJones"}, {"table_size", "1e3"},
    {"VisitModel", "VisitModelCell"}, {"min_length", "3"}}));
  system.add(MakePotential({{"Model", "ChargeScreened"},
    {"erfc_table_size", "1e4"}}));
  system.precompute();
  const double energy = system.energy();
  EXPECT_EQ("ModelTwoBodyTable", system.potential(0).model().class_name());
  System system2 = test_serialize(system);
  EXPECT_EQ("ModelTwoBodyTable", system2.potential(0).model().class_name());
  EXPECT_EQ(energy, system2.energy());
}

}  // namespace feasst
