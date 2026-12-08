#include "utils/test/utils.h"
#include "utils/include/debug.h"
#include "utils/include/io.h"
#include "shape/include/half_space_tilted.h"
#include "shape/include/finite_cylinder.h"

namespace feasst {

TEST(FiniteCylinder, serialize) {
  auto finite_cylinder = MakeFiniteCylinder({{"radius", "5"},
    {"first_point", "0,0,0"},
    {"second_point", "0,0,2"}});
  std::shared_ptr<Shape> finite_cylinder2 = test_serialize<FiniteCylinder, Shape>(*finite_cylinder);

  EXPECT_TRUE (finite_cylinder2->is_inside(Position({0, 0, 1.49999}), 1.));
  EXPECT_FALSE(finite_cylinder2->is_inside(Position({0, 0, 1.50001}), 1.));
  EXPECT_TRUE (finite_cylinder2->is_inside(Position({0, 0, 0.50001}), 1.));
  EXPECT_FALSE(finite_cylinder2->is_inside(Position({0, 0, 0.49999}), 1.));
  EXPECT_TRUE (finite_cylinder2->is_inside(Position({0, 4.49999, 1}), 1.));
  EXPECT_FALSE(finite_cylinder2->is_inside(Position({0, 4.50001, 1}), 1.));

//  // visualize
//  std::vector<Position> grid = finite_cylinder2->grid(Position({6, 6, 4}),
//    Position({-6, -6, -4}));
//  for (const Position& pos : grid) {
//    std::cout << pos.coord(0) << " " << pos.coord(1) << " " << pos.coord(2) << std::endl;
//  }
}

TEST(FiniteCylinder, not_at_origin) {
  for (const std::string xy : {"0,0,", "10,0,"}) {
    auto cyl = MakeFiniteCylinder({{"radius", "1"}, {"first_point", xy + "1"},
                                   {"second_point", xy + "3"}});
    const double x = xy == "0,0," ? 0. : 10.;
    EXPECT_FALSE(cyl->is_inside(Position({x, 0, 0.99})));
    EXPECT_TRUE(cyl->is_inside(Position({x, 0, 1.01})));
    EXPECT_TRUE(cyl->is_inside(Position({x, 0, 2.99})));
    EXPECT_FALSE(cyl->is_inside(Position({x, 0, 3.01})));
    EXPECT_FALSE(cyl->is_inside(Position({x, 1.01, 2})));
  }
}

}  // namespace feasst
