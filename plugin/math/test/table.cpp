#include <cmath>
#include <vector>
#include "utils/test/utils.h"
#include "math/include/table.h"
#include "math/include/constants.h"

namespace feasst {

TEST(Table1D, interpolate) {
  auto table = MakeTable1D({{"num", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5), 0, NEAR_ZERO);
  table->set_data(0, 1.);
  auto table2 = std::make_shared<Table1D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5), 1./2., NEAR_ZERO);
  EXPECT_EQ(table2->bin_value(1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0.501), 1);
}

// Round off error near a bin must not shift the interpolation by an entire bin.
TEST(Table1D, interpolate_at_bins) {
  for (const int num : {11, 101, 181, 361, 1001}) {
    Table1D table(argtype({{"num", str(num)}}));
    for (int bin = 0; bin < num; ++bin) table.set_data(bin, bin);
    for (int bin = 0; bin < num; ++bin) {
      const double value = bin/static_cast<double>(num - 1);
      for (const double val : {std::nextafter(value, 0.), value,
                               std::nextafter(value, 1.)}) {
        EXPECT_NEAR(table.linear_interpolation(val), bin, 1e-8);
      }
    }
  }
}

TEST(Table, one_value_is_constant) {
  const Table1D table1(argtype({{"default_value", "3"}}));
  Table2D table2(argtype({{"num1", "2"}}));
  table2.set_data(0, 1, 1.);
  for (const double value : {0., 0.5, 1.}) {
    EXPECT_EQ(3., table1.linear_interpolation(value));
    EXPECT_EQ(3., table1.forward_difference_interpolation(value));
    double result;
    table1.forward_difference_interpolation(&value, 1, &result);
    EXPECT_EQ(3., result);
    EXPECT_NEAR(0.25, table2.linear_interpolation(value, 0.25), 1e-7);
  }
}

TEST(Table, set_data_with_different_size) {
  Table1D table1(argtype({{"num", "2"}}));
  table1.set_data(std::vector<double>({0, 1, 2, 3, 4}));
  EXPECT_EQ(0.25, table1.bin_spacing());
  EXPECT_NEAR(0.4, table1.linear_interpolation(0.1), 1e-12);
  EXPECT_NEAR(2.4, table1.linear_interpolation(0.6), 1e-12);
  Table2D table2(argtype({{"num0", "2"}, {"num1", "2"}}));
  table2.set_data(fvec2({{0, 1, 2}, {3, 4, 5}}));
  EXPECT_EQ(1., table2.bin_spacing(0));
  EXPECT_EQ(0.5, table2.bin_spacing(1));
  EXPECT_NEAR(1.5 + 1.5, table2.linear_interpolation(0.5, 0.75), 1e-6);
  Table6D table6;
  table6.set_data(Table6D(argtype({{"num0", "2"}, {"num1", "3"}, {"num2", "2"},
    {"num3", "2"}, {"num4", "2"}, {"num5", "5"}})).data());
  EXPECT_EQ(0.5, table6.bin_spacing(1));
  EXPECT_EQ(0.25, table6.bin_spacing(5));
}

TEST(Table1D, forward_difference_interpolate) {
  auto table = MakeTable1D({{"num", str(11)}, {"default_value", "0."}});
  for (int bin = 0; bin < table->num(); ++bin) {
    const double x = table->bin_value(bin);
    table->set_data(bin, std::erfc(x));
  }
  Table1D table2 = test_serialize(*table);
  for (double x = 0; x <= 0.9; x += 0.001) {
    const double diff_lin = std::erfc(x) - table->linear_interpolation(x);
    const double diff_fd = std::erfc(x) - table->forward_difference_interpolation(x);

    EXPECT_LT(std::abs(diff_lin), 0.002);
    EXPECT_LT(std::abs(diff_fd ), 0.0005);
    //INFO(x << " " << std::erfc(x) << " " << diff_lin << " " << diff_fd);
  }
}

TEST(Table2D, interpolate) {
  auto table = MakeTable2D(
    {{"num0", "2"}, {"num1", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5, 0.5), 0, NEAR_ZERO);
  table->set_data(0, 0, 1.);
  auto table2 = std::make_shared<Table2D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5, 0.5), 1./4., NEAR_ZERO);
  EXPECT_EQ(table2->bin_to_value(0, 1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.501), 1);
}

TEST(Table3D, interpolate) {
  auto table = MakeTable3D(
    {{"num0", "2"}, {"num1", "2"}, {"num2", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5, 0.5, 0.5), 0, NEAR_ZERO);
  table->set_data(0, 0, 0, 1.);
  auto table2 = std::make_shared<Table3D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5, 0.5, 0.5), 1./8., NEAR_ZERO);
  EXPECT_EQ(table2->bin_to_value(0, 1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.501), 1);
  table2->write("tmp/tab3dint");
  auto table3 = MakeTable3D("tmp/tab3dint");
  EXPECT_NEAR(table3->linear_interpolation(0.5, 0.5, 0.5), 1./8., NEAR_ZERO);
  EXPECT_EQ(table3->bin_to_value(0, 1), 1);
  EXPECT_EQ(table3->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table3->value_to_nearest_bin(0, 0.501), 1);
}

TEST(Table4D, interpolate) {
  auto table = MakeTable4D({{"num0", "2"}, {"num1", "2"}, {"num2", "2"},
    {"num3", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5, 0.5, 0.5, 0.5), 0, NEAR_ZERO);
  table->set_data(0, 0, 0, 0, 1.);
  auto table2 = std::make_shared<Table4D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5, 0.5, 0.5, 0.5), 1./std::pow(2, 4), NEAR_ZERO);
  EXPECT_EQ(table2->bin_to_value(0, 1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.501), 1);
}

TEST(Table5D, interpolate) {
  auto table = MakeTable5D({{"num0", "2"}, {"num1", "2"}, {"num2", "2"},
    {"num3", "2"}, {"num4", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5, 0.5, 0.5, 0.5, 0.5), 0, NEAR_ZERO);
  table->set_data(0, 0, 0, 0, 0, 1.);
  auto table2 = std::make_shared<Table5D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5, 0.5, 0.5, 0.5, 0.5), 1./std::pow(2, 5), NEAR_ZERO);
  EXPECT_EQ(table2->bin_to_value(0, 1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.501), 1);
}

TEST(Table6D, interpolate) {
  auto table = MakeTable6D({{"num0", "2"}, {"num1", "2"}, {"num2", "2"},
    {"num3", "2"}, {"num4", "2"}, {"num5", "2"}, {"default_value", "0."}});
  EXPECT_NEAR(table->linear_interpolation(0.5, 0.5, 0.5, 0.5, 0.5, 0.5), 0, NEAR_ZERO);
  table->set_data(0, 0, 0, 0, 0, 0, 1.);
  auto table2 = std::make_shared<Table6D>(test_serialize(*table));
  EXPECT_NEAR(table2->linear_interpolation(0.5, 0.5, 0.5, 0.5, 0.5, 0.5), 1./std::pow(2, 6), NEAR_ZERO);
  EXPECT_EQ(table2->bin_to_value(0, 1), 1);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.45), 0);
  EXPECT_EQ(table2->value_to_nearest_bin(0, 0.501), 1);
}

// The interpolation of many values is the same as of each value.
TEST(Table1D, forward_difference_interpolation_many) {
  auto table = MakeTable1D({{"num", "101"}});
  for (int bin = 0; bin < table->num(); ++bin) {
    const double x = table->bin_value(bin);
    table->set_data(bin, std::erfc(3.*x + 0.1)/(x + 0.1));
  }
  std::vector<double> values;
  for (int i = 0; i <= 1000; ++i) {
    values.push_back(0.001*i);
  }
  values.push_back(0.999999999);
  std::vector<double> results(values.size());
  table->forward_difference_interpolation(values.data(),
    static_cast<int>(values.size()), results.data());
  for (int i = 0; i < static_cast<int>(values.size()); ++i) {
    EXPECT_EQ(table->forward_difference_interpolation(values[i]), results[i]);
  }
  // the results may be the same array as the values
  table->forward_difference_interpolation(values.data(),
    static_cast<int>(values.size()), values.data());
  EXPECT_EQ(results, values);

  // a value beyond the table is an error, as for one value
  std::vector<double> beyond = {0.5, 1.5, 0.2};
  TRY(
    table->forward_difference_interpolation(beyond.data(), 3, results.data());
    CATCH_PHRASE("beyond num");
  );
}

}  // namespace feasst
