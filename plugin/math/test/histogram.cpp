#include "utils/test/utils.h"
#include "math/include/histogram.h"
#include "math/include/constants.h"
#include "utils/include/debug.h"

namespace feasst {

/// HWH fix this testing
/// HWH test setting bins by formula.

// in order to test writing/reading restarts, and cloning,
//  this function was constructed to call 4 times
void testhist(Histogram *h) {
  EXPECT_NEAR(-2, h->min(), NEAR_ZERO);
  EXPECT_NEAR(6, h->max(), NEAR_ZERO);
  EXPECT_EQ(4, int(h->histogram().size()));
  EXPECT_EQ(1, h->histogram()[0]);
  EXPECT_EQ(1, h->histogram()[1]);
  EXPECT_EQ(1, h->histogram()[2]);
  EXPECT_EQ(1, h->histogram()[3]);
  EXPECT_NEAR(-1, h->center_of_bin(0), NEAR_ZERO);
  EXPECT_NEAR(1, h->center_of_bin(1), NEAR_ZERO);
  EXPECT_NEAR(3, h->center_of_bin(2), NEAR_ZERO);
  EXPECT_NEAR(5, h->center_of_bin(3), NEAR_ZERO);
  EXPECT_NEAR(0, h->bin(-2), NEAR_ZERO);
  EXPECT_NEAR(0, h->bin(-1e-15), NEAR_ZERO);
  EXPECT_NEAR(1, h->bin(0), NEAR_ZERO);
  EXPECT_NEAR(3, h->bin(5.5), NEAR_ZERO);
}

void testhistCenterZero(Histogram *h) {
  EXPECT_NEAR(-3, h->min(), NEAR_ZERO);
  EXPECT_NEAR(5, h->max(), NEAR_ZERO);
  EXPECT_EQ(4, int(h->histogram().size()));
  EXPECT_EQ(1, h->histogram()[0]);
  EXPECT_EQ(1, h->histogram()[1]);
  EXPECT_EQ(1, h->histogram()[2]);
  EXPECT_EQ(1, h->histogram()[3]);
  EXPECT_NEAR(-2, h->center_of_bin(0), NEAR_ZERO);
  EXPECT_NEAR(0, h->center_of_bin(1), NEAR_ZERO);
  EXPECT_NEAR(2, h->center_of_bin(2), NEAR_ZERO);
  EXPECT_NEAR(4, h->center_of_bin(3), NEAR_ZERO);
  EXPECT_NEAR(0, h->bin(-2), NEAR_ZERO);
  EXPECT_NEAR(0, h->bin(-1-1e-15), NEAR_ZERO);
  EXPECT_NEAR(1, h->bin(0), NEAR_ZERO);
  EXPECT_NEAR(3, h->bin(4), NEAR_ZERO);
}

TEST(Histogram, constructor) {
  { Histogram h;
    h.set_width_center(2, 3);
    h.add(3);
    EXPECT_NEAR(4, h.max(), NEAR_ZERO);
    EXPECT_NEAR(2, h.min(), NEAR_ZERO);
  }

  { Histogram h;
    h.set_width_center(2, -3);
    h.add(-3);
    EXPECT_NEAR(-2, h.max(), NEAR_ZERO);
    EXPECT_NEAR(-4, h.min(), NEAR_ZERO);
  }

  { Histogram h;
    h.set_width_center(2, 1);
    h.add(0);
    EXPECT_NEAR(2, h.max(), NEAR_ZERO);
    EXPECT_NEAR(0, h.min(), NEAR_ZERO);
    EXPECT_NEAR(0, h.bin(0), NEAR_ZERO);
    EXPECT_NEAR(1, h.center_of_bin(0), NEAR_ZERO);
    h.add(5);
    EXPECT_NEAR(6, h.max(), NEAR_ZERO);
    EXPECT_EQ(3, int(h.size()));
    EXPECT_EQ(1, h.histogram()[0]);
    EXPECT_EQ(0, h.histogram()[1]);
    EXPECT_EQ(1, h.histogram()[2]);

    h.add(3);
    EXPECT_EQ(1, h.histogram()[1]);

    h.add(-1);

    testhist(&h);

//    h.writeRestart("tmp/tmph");
//    Histogram h2("tmp/tmph");
//    Histogram* h3 = h.clone();
//    shared_ptr<Histogram> h4 = h.cloneShrPtr();
//
//    testhist(&h2);
//    testhist(h3);
//    testhist(h4.get());
//
//    delete h3;
  }

  { Histogram h;
    h.set_width_center(2, 0);
    h.add(0);
    EXPECT_NEAR(1, h.max(), NEAR_ZERO);
    EXPECT_NEAR(-1, h.min(), NEAR_ZERO);
    EXPECT_NEAR(0, h.bin(0), NEAR_ZERO);
    EXPECT_NEAR(0, h.center_of_bin(0), NEAR_ZERO);
    h.add(4);
    EXPECT_NEAR(5, h.max(), NEAR_ZERO);
    EXPECT_EQ(3, int(h.size()));
    EXPECT_EQ(1, h.histogram()[0]);
    EXPECT_EQ(0, h.histogram()[1]);
    EXPECT_EQ(1, h.histogram()[2]);

    h.add(2);
    EXPECT_EQ(1, h.histogram()[1]);

    h.add(-2);

    testhistCenterZero(&h);

    // serialize
    Histogram h2 = test_serialize(h);
    testhistCenterZero(&h2);
    EXPECT_EQ(1, h2.histogram()[1]);
  }
}

TEST(Histogram, args) {
  Histogram hist({{"width", "0.1"}, {"max", "6"}});
  Histogram hist2 = test_serialize(hist);
  EXPECT_EQ(61, hist2.size());
  // INFO(hist2.str());
  TRY(
    Histogram hist3({{"width", "0.3"}, {"max", "1"}});
    CATCH_PHRASE("do not align with width");
  );
}

TEST(Histogram, bin_with_variable_width) {
  Histogram hist;
  hist.set_edges(std::vector<double>({0, 1, 3, 6}));
  EXPECT_EQ(0, hist.bin(0.));
  EXPECT_EQ(0, hist.bin(0.5));
  EXPECT_EQ(1, hist.bin(1.));
  EXPECT_EQ(1, hist.bin(2.));
  EXPECT_EQ(2, hist.bin(5.));
  EXPECT_EQ(2, hist.bin(6.));
  hist.add(5.);
  EXPECT_EQ(1, hist.histogram()[2]);

  // variable edges replace a constant width
  Histogram hist2;
  hist2.set_width_center(1, 0);
  hist2.set_edges(std::vector<double>({0, 1, 10, 100}));
  EXPECT_EQ(2, hist2.bin(50.));
}

TEST(Histogram, add_on_edges) {
  for (const std::string width : {"1", "0.1", "0.01"}) {
    Histogram hist({{"width", width}, {"min", "1"}, {"max", "3"}});
    const int size = hist.size();
    hist.add(hist.min());
    hist.add(hist.max());
    EXPECT_EQ(size, hist.size());
    EXPECT_EQ(1, hist.histogram().front());
    EXPECT_EQ(1, hist.histogram().back());
  }
}

// Expanding a histogram does not change how its copies expand.
TEST(Histogram, expand_copy) {
  Histogram hist;
  hist.set_width_center(1, 0);
  Histogram copy = hist;
  hist.add(-3);
  copy.add(-1);
  copy.add(2);
  EXPECT_EQ(std::deque<double>({-3.5, -2.5, -1.5, -0.5, 0.5}), hist.edges());
  EXPECT_EQ(std::deque<double>({-1.5, -0.5, 0.5, 1.5, 2.5}), copy.edges());
  hist.add(1);
  EXPECT_EQ(1.5, hist.max());
}

}  // namespace feasst
