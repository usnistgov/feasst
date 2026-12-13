#include "utils/test/utils.h"
#include "configuration/test/config_utils.h"
#include "system/include/bond_visitor.h"
#include "system/include/bond_square_well.h"
#include "system/include/angle_square_well.h"
#include "math/include/constants.h"
#include "math/include/utils_math.h"

namespace feasst {

TEST(BondVisitor, spce) {
  Configuration config = spce_sample1();
  EXPECT_EQ(2, config.particle_type(0).num_bonds());
  EXPECT_EQ(1, config.unique_type(0).num_bonds());
  EXPECT_NEAR(1., config.unique_type(0).bond(0).property("length"), NEAR_ZERO);
  BondVisitor visitor;
  BondSquareWell model;
  visitor.compute_all(config);
  DEBUG(visitor.energy()/NEAR_INFINITY);
  EXPECT_EQ(0, visitor.energy());
  AngleSquareWell angle;
  visitor.compute_all(config);
  EXPECT_EQ(0, visitor.energy());

  BondVisitor visitor2 = test_serialize(visitor);
  BondSquareWell model2 = test_serialize(model);
  AngleSquareWell angle2 = test_serialize(angle);
}

TEST(AngleSquareWell, deprecated_minimum_maximum) {
  auto config = MakeConfiguration({{"cubic_side_length", "10"},
    {"particle_type", "../plugin/configuration/test/data/angle_square_well_deprecated.txt"}});
  const Angle& angle = config->unique_type(0).angle(0);
  AngleSquareWell model;
  EXPECT_EQ(0., model.energy(degrees_to_radians(90.), angle));
  EXPECT_EQ(NEAR_INFINITY, model.energy(degrees_to_radians(50.), angle));
  EXPECT_EQ(NEAR_INFINITY, model.energy(degrees_to_radians(130.), angle));
}

}  // namespace feasst
