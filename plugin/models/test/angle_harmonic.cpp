#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "system/include/bond_visitor.h"

namespace feasst {

// In 2D, the order of the sites in each angle determines the angle.
TEST(AngleHarmonic, angles_of_same_type_2d) {
  Configuration config({{"side_length", "20,20"},
    {"particle_type", "hex:../plugin/models/test/data/hexagon2d.txt"},
    {"add_num_hex_particles", "1"}});
  BondVisitor visitor;
  visitor.compute_all(config);
  EXPECT_NEAR(0., visitor.energy_three_body(), 1e-12);
}

}  // namespace feasst
