#include <cmath>
#include "utils/test/utils.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"
#include "math/include/random_mt19937.h"
#include "math/include/position.h"

namespace feasst {

TEST(Position, getset) {
  auto pos = Position().set_vector({0., 0., 0.});
  EXPECT_EQ(3, pos.size());
  std::vector<double> x = {3.5, 796.4, -45.4};
  pos.set_vector(x);
  std::vector<double> x2 = pos.coord();
  EXPECT_EQ(x, x2);
  EXPECT_EQ(3, x.size());
  EXPECT_EQ(pos.coord(1), 796.4);
  EXPECT_NEAR(pos.dot_product(pos), 636326.37, NEAR_ZERO);
  EXPECT_NEAR(pos.dot_product(pos), pos.squared_distance(), NEAR_ZERO);

  // serialize
  Position pos2 = test_serialize(pos);
  EXPECT_EQ(pos.coord(), pos2.coord());
}

TEST(Position, cross_product) {
  auto a = Position().set_vector({1, 2, 3});
  auto b = Position().set_vector({3.5, 3.5, 3.5});
  Position c = a.cross_product(b);
  EXPECT_NEAR(-3.5, c.coord(0), 1e-10);
  EXPECT_NEAR(7., c.coord(1), 1e-10);
  EXPECT_NEAR(-3.5, c.coord(2), 1e-10);
}

TEST(Position, nearest_distance_to_axis) {
  auto x0 = Position().set_vector({1., 2., 3.});
  auto x1 = Position().set_vector({2., 3., 4.});
  auto x2 = Position().set_vector({3., 4., 5.});
  EXPECT_NEAR(x0.nearest_distance_to_axis(x1, x2), 0, NEAR_ZERO);
}

TEST(Position, nearest_distance_to_axis2) {
  auto x0 = Position().set_vector({2.354, -1, 1.});
  auto x1 = Position().set_vector({0, -1., 0.});
  auto x2 = Position().set_vector({0., -1., 1});
  EXPECT_NEAR(x0.nearest_distance_to_axis(x1, x2), 2.354, NEAR_ZERO);
}

TEST(Position, orthogonal) {
  RandomMT19937 random;
  Position xa, xb;
  xa.set_to_origin(3);
  xb.set_to_origin(3);
  for (int i = 0; i < 100; ++i) {
    random.unit_sphere_surface(&xa);
    xb.orthogonal(xa);
    EXPECT_NEAR(0, xa.dot_product(xb), NEAR_ZERO);
    for (const double distance : {1e3, 1e6}) {
      Position xc = xa;
      xc.multiply(distance);
      xb.orthogonal(xc);
      EXPECT_NEAR(0, xa.dot_product(xb), NEAR_ZERO);
    }
  }
}

TEST(Position, reflect) {
  Position x0({0, 0, 0});
  Position x1({1, -6.3, 0.3});
  x1.reflect(x0);
  EXPECT_NEAR(-1, x1.coord(0), NEAR_ZERO);
  EXPECT_NEAR(6.3, x1.coord(1), NEAR_ZERO);
  EXPECT_NEAR(-0.3, x1.coord(2), NEAR_ZERO);
  Position x2({-0.5, 5.3, -0.7});
  x1.reflect(x2);
  EXPECT_NEAR(0, x1.coord(0), NEAR_ZERO);
  EXPECT_NEAR(4.3, x1.coord(1), NEAR_ZERO);
  EXPECT_NEAR(-1.1, x1.coord(2), NEAR_ZERO);
}

TEST(Position, distance) {
  Position x1({1, 2, 3.4}), x2({-5, 8.4, 75});
  EXPECT_NEAR(x1.distance(x2), 72.135428188928074, NEAR_ZERO);
}

TEST(Position, vertex_angle_radians) {
  Position ri({0, 0, 0}), rj({1, 0, 0}), rk({1, 1, 0});
  EXPECT_DOUBLE_EQ(rj.vertex_angle_radians(ri, rk), PI/2.);
}

// maintain chirality in 2d
TEST(Position, vertex_angle_2d_chiral) {
  Position ri(argtype({{"csv", "0.5,0"}}));
  Position rj(argtype({{"csv", "0,0"}}));
  Position rk(argtype({{"csv", "0,0.5"}}));
  EXPECT_DOUBLE_EQ(rj.vertex_angle_radians(ri, rk), 3./2.*PI);
  EXPECT_DOUBLE_EQ(rj.vertex_angle_radians(rk, ri), 1./2.*PI);
}

TEST(Position, torsion_angle_radians) {
  Position ri({0, 0, 0}), rj({1, 0, 0}), rk({1, 1, 0}), rl({1, 1, 1});
  EXPECT_DOUBLE_EQ(ri.torsion_angle_radians(rj, rk, rl), PI/2.);
}

TEST(Position, torsion_angle_radians_signed) {
  // Look down the z-axis from l to i, with j at the origin and k behind.
  const Position rj({0, 0, 0}), rk({0, 0, -1.5}), rl({2, 0, -2});
  for (int degrees = -175; degrees <= 180; degrees += 5) {
    const double phi = degrees*PI/180.;
    const Position ri({std::cos(phi), std::sin(phi), 0.3});
    const Position mirror({std::cos(phi), -std::sin(phi), 0.3});
    EXPECT_NEAR(phi, ri.torsion_angle_radians(rj, rk, rl), 1e-14);
    // the order is reversible
    EXPECT_NEAR(phi, rl.torsion_angle_radians(rk, rj, ri), 1e-14);
    if (degrees != 180) {
      EXPECT_NEAR(-phi, mirror.torsion_angle_radians(rj, rk, rl), 1e-14);
    }
  }
  // trans is always PI and never -PI
  for (const double zero : {0., -0.}) {
    const Position ri({-1, zero, 0.3});
    EXPECT_DOUBLE_EQ(PI, ri.torsion_angle_radians(rj, rk, rl));
    EXPECT_DOUBLE_EQ(PI, rl.torsion_angle_radians(rk, rj, ri));
  }
}

TEST(Position, dimension) {
  Position two(argtype({{"dimension", "2"}}));
  EXPECT_EQ(2, two.dimension());
  EXPECT_NEAR(0, two.coord(0), NEAR_ZERO);
  EXPECT_NEAR(0, two.coord(1), NEAR_ZERO);
  Position three(argtype({{"dimension", "3"}}));
  EXPECT_EQ(3, three.dimension());
  EXPECT_NEAR(0, three.coord(0), NEAR_ZERO);
  EXPECT_NEAR(0, three.coord(1), NEAR_ZERO);
  EXPECT_NEAR(0, three.coord(2), NEAR_ZERO);
}

}  // namespace feasst
