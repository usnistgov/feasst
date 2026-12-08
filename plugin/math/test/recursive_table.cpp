
#include "utils/test/utils.h"
#include "math/include/recursive_table.h"

namespace feasst {

TEST(RecursiveTable1D, serialize) {
  auto obj = std::make_unique<RecursiveTable1D>(argtype({{"num", "2"}}));
  auto obj2 = test_serialize_unique(*obj);
}

/**
  |                |   o...o   o   |               |
 z=0             z=1/3           z=2/3            z=1
f(z)=1         f(z)=0.5         f(z)=0           f(z)=-0.1

      second level -> .7  .3  .8
  third level between 0.7 and 0.3-> 1.1 -0.5
 */
TEST(RecursiveTable1D, linear) {
  auto tab = std::make_unique<RecursiveTable1D>(argtype({{"num", "4"}}));
  tab->set_data(0, 1.);
  tab->set_data(1, 0.5);
  tab->set_data(2, 0.0);
  tab->set_data(3, -0.1);
  auto tab2 = std::make_unique<RecursiveTable1D>(argtype({{"num", "5"}}));
  tab2->set_data(0, 0.5);
  tab2->set_data(1, 0.7);
  tab2->set_data(2, 0.3);
  tab2->set_data(3, 0.8);
  tab2->set_data(4, 0.0);
  auto tab3 = std::make_unique<RecursiveTable1D>(argtype({{"num", "4"}}));
  tab3->set_data(0, 0.7);
  tab3->set_data(1, 1.1);
  tab3->set_data(2, -0.5);
  tab3->set_data(3, 0.3);
  tab2->insert(1, *tab3);
  tab->insert(1, *tab2);
  EXPECT_NEAR(tab->linear_interpolation(2./3. + 1./6.), -0.05, 1e-12);
  EXPECT_NEAR(tab->linear_interpolation(0.4), 0.5+0.2/0.25*0.2, 1e-12);
  EXPECT_NEAR(tab->linear_interpolation(0.45), 0.78, 1e-12);
}

// Return a table with the given value, and two levels of nested tables with
// multiples of that value.
template <typename T>
T nested_table(const int dimension, const double value) {
  auto args = [dimension](const double val) {
    argtype args = {{"default_value", str(val)}};
    if (dimension == 1) {
      args["num"] = "3";
    } else {
      for (int dim = 0; dim < dimension; ++dim) {
        args["num" + str(dim)] = dim == 0 ? "3" : "2";
      }
    }
    return args;
  };
  T table(args(value)), nested(args(2*value)), nested2(args(3*value));
  const std::vector<int> bins(dimension, 0);
  nested.insert(bins, nested2);
  table.insert(bins, nested);
  return table;
}

template <typename T>
void test_combine(const int dimension) {
  // without nested tables
  const T base(dimension == 1 ? argtype({{"num", "2"}, {"default_value", "4"}}) :
                                argtype({{"num0", "2"}, {"default_value", "4"}}));
  EXPECT_TRUE(base.is_equal(base.combine({&base, &base})));

  // with nested tables
  const T table = nested_table<T>(dimension, 1.);
  const T combined = table.combine({&table, &table});
  EXPECT_TRUE(table.is_equal(combined));
  EXPECT_NEAR(3., combined.linear_interpolation(std::vector<double>(dimension, 0.1)), 1e-6);

  // all levels of nested tables are added.
  T added = nested_table<T>(dimension, 0.);
  EXPECT_FALSE(table.is_equal(added));
  for (int proc = 0; proc < 2; ++proc) added.add_rparallel(table, proc, 2);
  EXPECT_TRUE(table.is_equal(added));
}

TEST(RecursiveTable, combine) {
  test_combine<RecursiveTable1D>(1);
  test_combine<RecursiveTable2D>(2);
  test_combine<RecursiveTable3D>(3);
  test_combine<RecursiveTable5D>(5);
  test_combine<RecursiveTable6D>(6);
}

}  // namespace feasst
