#include "utils/test/utils.h"
#include "math/include/formula.h"
#include "math/include/accumulator.h"
#include "math/include/constants.h"
#include "math/include/random_mt19937.h"

namespace feasst {

TEST(Accumulator, constructor) {
  Accumulator a;
  EXPECT_NEAR(-NEAR_INFINITY, a.max(), 1);
  EXPECT_NEAR(NEAR_INFINITY, a.min(), 1);

  TRY(
    a.last_value();
    CATCH_PHRASE("no values accumul");
  );
  std::vector<double> vals;
  for (int i = 0; i < 20; ++i) {
    a.accumulate(i);
    vals.push_back(i);
  }
  EXPECT_EQ(19, a.last_value());
  EXPECT_EQ(20, a.num_values());
  EXPECT_NEAR(19/2., a.average(), NEAR_ZERO);
  EXPECT_NEAR(5.916079783, a.std(), 1e-10);
  EXPECT_NEAR(1.3228756555322954, a.block_stdev(), 1e-10);
  EXPECT_NEAR(19, a.max(), NEAR_ZERO);
  EXPECT_NEAR(0, a.min(), NEAR_ZERO);

//  INFO("block size " << a.block_size()[0]);
//  for (const auto bl : a.blocks()) {
//    INFO(feasst_str(bl));
//  }
  EXPECT_EQ(vals, a.blocks()[0]);

  // copy a using copy constructor and constructor and test
  //Accumulator b(a.num_values(), a.sum(), a.sum_of_squared());

  // serialize
  Accumulator b = test_serialize(a);

  Accumulator c = a;
  EXPECT_EQ(b.num_values(), c.num_values());
  EXPECT_EQ(b.sum(), c.sum());
  EXPECT_EQ(b.sum_of_squared(), c.sum_of_squared());
  EXPECT_EQ(b.average(), c.average());
  EXPECT_EQ(b.std(), c.std());

  // reset a and test
  a.reset();
  EXPECT_NEAR(0., a.average(), NEAR_ZERO);
  EXPECT_EQ(0, a.num_values());
  EXPECT_EQ(0, a.sum());
  EXPECT_EQ(0, a.sum_of_squared());
}

TEST(Accumulator, is_equivalent) {
  auto a = MakeAccumulator();
  auto b = MakeAccumulator();
  std::vector<double> avals = {5, 6, 4, 5.5, 4, 6, 5.1};
  std::vector<double> bvals = {8, 9, 7, 6.8, 10, 5};
  for (const double v : avals) a->accumulate(v);
  for (const double v : bvals) b->accumulate(v);
  EXPECT_FALSE(a->is_equivalent(*b, 2, 1));
  EXPECT_TRUE(a->is_equivalent(*b, 10, 1));
}

class Square : public Formula {
 public:
  double evaluate(const double y) const override { return y*y; }
};

TEST(Accumulator, largest_block) {
  auto a = MakeAccumulator();
  std::vector<double> avals = {5, 6, 4, 5.5, 4, 6, 5.1};
  for (const double v : avals) a->accumulate(v);
  EXPECT_EQ(a->blocks()[0].size(), 7);
  EXPECT_EQ(a->blocks()[1].size(), 3);
  EXPECT_EQ(a->blocks()[2].size(), 1);
  EXPECT_EQ(a->blocks()[3].size(), 0);
  EXPECT_EQ(a->blocks()[0][0], 5);
  EXPECT_EQ(a->blocks()[0][1], 6);
  EXPECT_EQ(a->blocks()[0][2], 4);
  EXPECT_EQ(a->blocks()[0][3], 5.5);
  EXPECT_EQ(a->blocks()[1][0], 5.5);
  EXPECT_EQ(a->blocks()[1][1], 4.75);
  EXPECT_EQ(a->blocks()[1][2], 5);
  EXPECT_EQ(a->blocks()[2][0], 5.125);
  EXPECT_EQ(a->largest_block_operation(), 1);
  EXPECT_EQ(a->largest_blocks()[0], 5.5);
  EXPECT_EQ(a->largest_blocks()[1], 4.75);
  EXPECT_EQ(a->largest_blocks()[2], 5);
  EXPECT_EQ(a->largest_blocks().size(), 3);
  Square sq;
  DEBUG(a->block_stdev(sq));
}

TEST(Accumulator, serialize_with_inf) {
  Accumulator acc;
  acc.accumulate(std::numeric_limits<long double>::max());
  acc.accumulate(std::numeric_limits<long double>::max());
//  Accumulator acc2 = test_serialize(acc);
}

TEST(Accumulator, block_average_of_constant) {
  Accumulator acc;
  // enough values to make new, larger block sizes.
  for (int i = 0; i < 6400; ++i) acc.accumulate(-1000.);
  EXPECT_GT(acc.block_size().back(), 32);
  for (const std::vector<double>& blocks : acc.blocks()) {
    for (const double block : blocks) {
      EXPECT_NEAR(block, -1000., 1e-10);
    }
  }
  EXPECT_NEAR(acc.block_stdev(), 0., 1e-10);
}

// The blocks do not depend on the number of moments.
TEST(Accumulator, blocks_with_one_moment) {
  Accumulator one(argtype({{"num_moments", "1"}})), five;
  for (int i = 0; i < 1000; ++i) {
    one.accumulate(i);
    five.accumulate(i);
  }
  EXPECT_EQ(1000, one.num_values());
  EXPECT_EQ(five.block_size(), one.block_size());
  EXPECT_EQ(five.blocks(), one.blocks());
}

TEST(Accumulator, serialize_last_value) {
  Accumulator acc(argtype({{"max_block_operations", "0"}, {"num_moments", "2"}}));
  acc.accumulate(3.);
  acc.accumulate(5.);
  EXPECT_EQ(5., test_serialize(acc).last_value());

}

// The block averages, which are not serialized, are rebuilt from the blocks,
// and copies accumulate separately.
TEST(Accumulator, serialize_block_averages) {
  Accumulator acc;
  EXPECT_TRUE(test_serialize(acc).is_equal(acc, 0.));
  for (int i = 0; i < 1000; ++i) acc.accumulate(std::sin(i));
  Accumulator acc2 = test_serialize(acc);
  EXPECT_TRUE(acc2.is_equal(acc, 0.));
  for (int op = 0; op < acc.max_block_operations(); ++op) {
    EXPECT_EQ(acc.block_stdev(op), acc2.block_stdev(op));
  }
  Accumulator acc3(acc);
  for (int i = 0; i < 100; ++i) {
    acc.accumulate(std::cos(i));
    acc2.accumulate(std::cos(i));
  }
  EXPECT_TRUE(acc2.is_equal(acc, 0.));
  EXPECT_FALSE(acc3.is_equal(acc, 0.));
  for (int op = 0; op < acc3.max_block_operations(); ++op) {
    EXPECT_EQ(static_cast<int>(acc3.blocks()[op].size()),
              acc3.block_averages()[op]->num_values());
  }
}

// Valgrind emulates long double with only double precision, which is insufficient.
TEST(Accumulator, stdev_with_large_average_NOVALGRIND) {
  for (const double av : {0., 1e6, 1e8}) {
    Accumulator acc;
    for (int i = 0; i < 1000; ++i) acc.accumulate(av + (i % 2 == 0 ? 1. : -1.));
    EXPECT_NEAR(acc.stdev(), std::sqrt(1000./999.), 0.01);
  }
}

// Compare many independent, identical distributions of uncorrelated values.
TEST(Accumulator, block_statistics) {
  RandomMT19937 random(argtype({{"seed", "1234"}}));
  const int num_samples = 500, num_values = 500;
  Accumulator block_stdev, std_of_std;
  int num_different = 0;
  std::shared_ptr<Accumulator> previous;
  for (int sample = 0; sample < num_samples; ++sample) {
    // use enough operations that the block size of the first is always one.
    auto acc = MakeAccumulator({{"max_block_operations", "10"}});
    for (int i = 0; i < num_values; ++i) acc->accumulate(random.standard_normal());
    block_stdev.accumulate(acc->block_stdev(0));
    std_of_std.accumulate(acc->block_std_of_std(0));
    if (previous && !acc->is_equivalent(*previous, 2)) ++num_different;
    previous = acc;
  }
  EXPECT_NEAR(std_of_std.average()/block_stdev.stdev(), 1., 0.2);
  // approximately 5% are expected to differ by more than two stdev.
  EXPECT_NEAR(num_different/static_cast<double>(num_samples), 0.05, 0.04);
}

TEST(Accumulator, reset_partial_blocks) {
  Accumulator acc;
  acc.accumulate(100.);
  acc.reset();
  acc.accumulate(0.);
  acc.accumulate(0.);
  EXPECT_EQ(acc.blocks()[1].size(), 1);
  EXPECT_EQ(acc.blocks()[1][0], 0.);
}

}  // namespace feasst
