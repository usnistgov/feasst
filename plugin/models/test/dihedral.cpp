#include "utils/test/utils.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>
#include "utils/include/io.h"
#include "math/include/accumulator.h"
#include "math/include/constants.h"
#include "math/include/random_mt19937.h"
#include "configuration/include/bond.h"
#include "system/include/rigid_dihedral.h"
#include "models/include/dihedral_harmonic.h"
#include "models/include/dihedral_periodic.h"
#include "models/include/dihedral_ryckaert_bellemans.h"
#include "models/include/dihedral_trappe.h"

namespace feasst {

Dihedral cosine_dihedral(const std::vector<double>& coeff) {
  Dihedral dihedral;
  for (int i = 0; i < 4; ++i) dihedral.add_property("c" + str(i), coeff[i]);
  return dihedral;
}

Dihedral harmonic_dihedral(const double equilibrium_degrees) {
  Dihedral dihedral;
  dihedral.add_property("equilibrium_degrees", equilibrium_degrees);
  dihedral.add_property("k_energy_per_radian_sq", 10);
  return dihedral;
}

Dihedral rigid_dihedral(const double degrees) {
  Dihedral dihedral;
  dihedral.add_property("degrees", degrees);
  dihedral.add_property("delta", 0.001);
  return dihedral;
}

TEST(DihedralHarmonic, one_signed_minimum) {
  DihedralHarmonic model;
  const Dihedral plus = harmonic_dihedral(60);
  EXPECT_NEAR(0., model.energy(PI/3., plus), NEAR_ZERO);
  EXPECT_NEAR(10.*std::pow(2.*PI/3., 2), model.energy(-PI/3., plus), 1e-12);
  EXPECT_NEAR(10.*std::pow(2.*PI/3., 2), model.energy(5.*PI/3., plus), 1e-12);
  EXPECT_NEAR(10.*PI*PI, model.energy(-2.*PI/3., plus), 1e-12);
  // -60 and 300 are equivalent
  for (const double degrees : {-60., 300.}) {
    const Dihedral minus = harmonic_dihedral(degrees);
    EXPECT_NEAR(0., model.energy(-PI/3., minus), 1e-12);
    EXPECT_NEAR(0., model.energy(5.*PI/3., minus), 1e-12);
    EXPECT_NEAR(10.*std::pow(2.*PI/3., 2), model.energy(PI/3., minus), 1e-12);
  }
  // the difference is periodic about trans
  for (const double degrees : {-180., 180.}) {
    const Dihedral trans = harmonic_dihedral(degrees);
    EXPECT_NEAR(0.1, model.energy(PI - 0.1, trans), 1e-12);
    EXPECT_NEAR(0.1, model.energy(-PI + 0.1, trans), 1e-12);
  }
  // sample only the well at 60 degrees
  RandomMT19937 random(argtype({{"seed", "123"}}));
  Accumulator angle, energy;
  for (int i = 0; i < 1e4; ++i) {
    const double radians = model.random_dihedral_radians(plus, 10., 3, &random);
    angle.accumulate(std::remainder(radians, 2.*PI));
    energy.accumulate(model.energy(radians, plus));
  }
  EXPECT_NEAR(PI/3., angle.average(), 5*angle.stdev_of_av());
  EXPECT_NEAR(0.05, energy.average(), 5*energy.stdev_of_av());
}

TEST(RigidDihedral, signed_and_periodic) {
  RigidDihedral model;
  EXPECT_EQ(0., model.energy(PI/3., rigid_dihedral(60)));
  EXPECT_EQ(NEAR_INFINITY, model.energy(-PI/3., rigid_dihedral(60)));
  EXPECT_EQ(0., model.energy(-PI/3., rigid_dihedral(-60)));
  EXPECT_EQ(0., model.energy(-PI/3., rigid_dihedral(300)));
  EXPECT_EQ(NEAR_INFINITY, model.energy(PI/3., rigid_dihedral(300)));
  for (const double degrees : {-180., 180.}) {
    EXPECT_EQ(0., model.energy(PI, rigid_dihedral(degrees)));
    EXPECT_EQ(0., model.energy(-PI + 1e-6, rigid_dihedral(degrees)));
  }
}

TEST(DihedralPeriodic, serialize) {
  DihedralPeriodic dihedral;
  auto dihedral2 = test_serialize(dihedral);
}

TEST(DihedralPeriodic, energy) {
  DihedralPeriodic model;
  // equivalent to TraPPE
  const Dihedral trappe = cosine_dihedral({0., 2.95, -0.567, 6.58});
  Dihedral periodic;
  periodic.add_property("k1", 2.95);
  periodic.add_property("k2", -0.567);
  periodic.add_property("delta2_degrees", 180);
  periodic.add_property("k3", 6.58);
  Dihedral shifted;
  shifted.add_property("k1", 1.5);
  shifted.add_property("delta1_degrees", 90);
  shifted.add_property("k6", -0.5);
  for (double radians = -PI; radians < 2*PI; radians += 0.1) {
    EXPECT_NEAR(DihedralTraPPE().energy(radians, trappe),
                model.energy(radians, periodic), 1e-12);
    const double en = model.energy(radians, shifted);
    EXPECT_NEAR(1.5*(1. + std::sin(radians)) - 0.5*(1. + std::cos(6.*radians)),
                en, 1e-12);
    EXPECT_GE(en, model.minimum_energy(shifted));
  }
  EXPECT_NEAR(-1., model.minimum_energy(shifted), NEAR_ZERO);
}

TEST(DihedralPeriodic, unrecognized_properties) {
  for (const std::string name : {"k7", "delta1_degrees", "delta2"}) {
    Dihedral dihedral;
    if (name == "delta2") dihedral.add_property("k2", 1.);
    dihedral.add_property(name, 1.);
    TRY(
      DihedralPeriodic().energy(0., dihedral);
      CATCH_PHRASE("DihedralPeriodic requires");
    );
  }
}

// Compare the average of sin(angle) with numerical integration.
// This is zero unless mirror images have different energies.
TEST(DihedralPeriodic, sample) {
  DihedralPeriodic model;
  Dihedral dihedral;
  dihedral.add_property("k1", -1.);
  dihedral.add_property("delta1_degrees", 50);
  dihedral.add_property("k3", 0.7);
  double numerator = 0., denominator = 0.;
  const int num = 1e4;
  for (int i = 0; i < num; ++i) {
    const double radians = 2.*PI*i/num;
    const double boltzmann = std::exp(-model.energy(radians, dihedral));
    numerator += std::sin(radians)*boltzmann;
    denominator += boltzmann;
  }
  RandomMT19937 random(argtype({{"seed", "123"}}));
  Accumulator sine;
  for (int i = 0; i < 1e5; ++i) {
    sine.accumulate(std::sin(
      model.random_dihedral_radians(dihedral, 1., 3, &random)));
  }
  EXPECT_GT(std::abs(numerator/denominator), 0.1);
  EXPECT_NEAR(numerator/denominator, sine.average(), 5*sine.stdev_of_av());
}

// Compare with the energies of both signs.
TEST(BondFourBody, is_mirror_symmetric) {
  Dihedral trans2, shifted;
  trans2.add_property("k2", 1.);
  trans2.add_property("delta2_degrees", 180);
  shifted.add_property("k2", 1.);
  shifted.add_property("delta2_degrees", 90);
  const Dihedral cosine = cosine_dihedral({0., 1., -0.5, 2.});
  const std::vector<std::pair<std::shared_ptr<BondFourBody>, Dihedral> > all = {
    {MakeDihedralTraPPE(), cosine},
    {MakeDihedralRyckaertBellemans(), cosine},
    {MakeDihedralPeriodic(), trans2},
    {MakeDihedralPeriodic(), shifted},
    {MakeDihedralHarmonic(), harmonic_dihedral(0)},
    {MakeDihedralHarmonic(), harmonic_dihedral(180)},
    {MakeDihedralHarmonic(), harmonic_dihedral(60)},
    {MakeRigidDihedral(), rigid_dihedral(180)},
    {MakeRigidDihedral(), rigid_dihedral(60)}};
  int num_symmetric = 0;
  for (const auto& model : all) {
    bool symmetric = true;
    for (int degrees = 0; degrees <= 180; degrees += 15) {
      const double radians = degrees*PI/180.;
      if (std::abs(model.first->energy(radians, model.second) -
                   model.first->energy(-radians, model.second)) > 1e-10) {
        symmetric = false;
      }
    }
    EXPECT_EQ(symmetric, model.first->is_mirror_symmetric(model.second));
    if (symmetric) ++num_symmetric;
  }
  EXPECT_EQ(6, num_symmetric);
}

// A constant added to the energy does not change the distribution,
// even if the energy is then negative.
TEST(BondFourBody, sample_negative_energy) {
  std::vector<std::shared_ptr<BondFourBody> > models = {
    MakeDihedralTraPPE(), MakeDihedralRyckaertBellemans()};
  for (auto model : models) {
    const Dihedral dihedral = cosine_dihedral({0., 1., -0.5, 2.});
    const Dihedral shifted = cosine_dihedral({-10., 1., -0.5, 2.});
    RandomMT19937 random(argtype({{"seed", "123"}}));
    RandomMT19937 random2(argtype({{"seed", "123"}}));
    for (int i = 0; i < 100; ++i) {
      EXPECT_NEAR(model->random_dihedral_radians(dihedral, 1., 3, &random),
                  model->random_dihedral_radians(shifted, 1., 3, &random2),
                  NEAR_ZERO);
    }
  }
}

TEST(BondFourBody, minimum_energy) {
  std::vector<std::shared_ptr<BondFourBody> > models = {
    MakeDihedralTraPPE(), MakeDihedralRyckaertBellemans()};
  for (auto model : models) {
    for (const std::vector<double>& coeff : std::vector<std::vector<double> >({
        {0., 2.95, -0.567, 6.58}, {1., -2., 3., -4.}, {0., 0., 2., 0.},
        {-3., 0.3, 0., 0.}, {0., -1., 0., 4.}, {0., 0., 0., 0.}})) {
      const Dihedral dihedral = cosine_dihedral(coeff);
      double min = NEAR_INFINITY;
      const int num = 1e4;
      for (int i = 0; i <= num; ++i) {
        min = std::min(min, model->energy(i*PI/num, dihedral));
      }
      EXPECT_NEAR(min, model->minimum_energy(dihedral), 1e-5);
    }
  }
}

}  // namespace feasst
