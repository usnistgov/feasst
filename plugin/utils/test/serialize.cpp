#include <cmath>
#include <cstring>
#include <deque>
#include <limits>
#include <sstream>
#include "utils/test/utils.h"
#include "utils/include/checkpoint.h"
#include "utils/include/serialize_extra.h"

namespace feasst {

typedef std::vector<std::vector<std::vector<double> > > vec3;

TEST(Serialize, serialize) {
  vec3 data = { { {1, 1}, {2, 2} }, { {3, 3}, {4, 4} } };
  std::stringstream ss;
  feasst_serialize(data, ss);
  vec3 data2;
  feasst_deserialize(&data2, ss);
  EXPECT_EQ(data, data2);
}

TEST(Serialize, inf) {
  const long double inf = 2*std::numeric_limits<long double>::max();
  std::stringstream ss;
  feasst_serialize(inf, ss);
  DEBUG(ss.str());
  long double inf2 = -1;
  feasst_deserialize(&inf2, ss);
  DEBUG(inf2);
  EXPECT_EQ(inf, inf2);
}

// Values after inf or nan must also be read correctly.
TEST(Serialize, inf_nan_float_and_deque) {
  const float inf = std::numeric_limits<float>::infinity();
  const std::vector<std::vector<float> > vec = {{1.5, inf}, {-inf, std::nanf("")}, {3}};
  const std::deque<double> deq = {1.5, inf, -inf, 1e-320, std::nan(""), 3};
  std::stringstream ss;
  feasst_serialize(vec, ss);
  feasst_serialize(deq, ss);
  feasst_serialize(7, ss);
  std::vector<std::vector<float> > vec2;
  std::deque<double> deq2;
  int seven;
  feasst_deserialize(&vec2, ss);
  feasst_deserialize(&deq2, ss);
  feasst_deserialize(&seven, ss);
  EXPECT_EQ(vec[0], vec2[0]);
  EXPECT_EQ(-inf, vec2[1][0]);
  EXPECT_TRUE(std::isnan(vec2[1][1]));
  EXPECT_EQ(vec[2], vec2[2]);
  ASSERT_EQ(6, deq2.size());
  for (const int i : {0, 1, 2, 3, 5}) EXPECT_EQ(deq[i], deq2[i]);
  EXPECT_TRUE(std::isnan(deq2[4]));
  EXPECT_EQ(7, seven);
}

// Floats require 9 digits to be exactly recovered.
TEST(Serialize, float_precision) {
  float val = 1000.;
  for (int i = 0; i < 1000; ++i) {
    val = std::nextafter(val, 2000.f);
    std::stringstream ss;
    feasst_serialize(val, ss);
    float val2;
    feasst_deserialize(&val2, ss);
    EXPECT_EQ(val, val2);
  }
}

// Every value is read back bit by bit, including -0 and subnormals, except
// the payload of nan.
template <typename T>
void test_exact_round_trip() {
  const T inf = std::numeric_limits<T>::infinity();
  const std::vector<T> values = {0, -T(0), std::numeric_limits<T>::denorm_min(),
    -3*std::numeric_limits<T>::denorm_min(), std::numeric_limits<T>::min(),
    std::numeric_limits<T>::max(), inf, -inf, T(1)/T(3), T(0.1)};
  std::stringstream ss;
  for (const T value : values) feasst_serialize(value, ss);
  feasst_serialize(std::numeric_limits<T>::quiet_NaN(), ss);
  feasst_serialize(T(7), ss);
  for (const T value : values) {
    T value2;
    feasst_deserialize(&value2, ss);
    EXPECT_EQ(0, std::memcmp(&value, &value2, sizeof(T))) << value;
  }
  T value2;
  feasst_deserialize(&value2, ss);
  EXPECT_TRUE(std::isnan(value2));
  feasst_deserialize(&value2, ss);
  EXPECT_EQ(T(7), value2);
  EXPECT_FALSE(ss.fail());
}

TEST(Serialize, exact_round_trip) {
  test_exact_round_trip<double>();
  test_exact_round_trip<float>();
}

// Valgrind emulates long double with only double precision.
TEST(Serialize, exact_round_trip_long_double_NOVALGRIND) {
  const long double values[] = {-0.L,
    std::numeric_limits<long double>::denorm_min(), 1.L/3.L,
    std::numeric_limits<long double>::infinity()};
  for (const long double value : values) {
    std::stringstream ss;
    feasst_serialize(value, ss);
    long double value2;
    feasst_deserialize(&value2, ss);
    EXPECT_EQ(value, value2);
    EXPECT_EQ(std::signbit(value), std::signbit(value2));
  }
}

TEST(Serialize, argtype) {
  const argtype& args = {{"hi", "you"}, {"0", "12"}};
  std::stringstream ss;
  feasst_serialize(args, ss);
  EXPECT_EQ(ss.str(), "2 1 0 1 12 1 hi 1 you ");
  argtype args2;
  feasst_deserialize(&args2, ss);
  EXPECT_EQ(args, args2);
  EXPECT_EQ(args2["hi"], "you");
  EXPECT_EQ(args2["0"], "12");
}

// A short string that appears to begin at a position beyond 2 GB.
class LargeBuffer : public std::stringbuf {
 public:
  explicit LargeBuffer(const std::string& str) : std::stringbuf(str) {}
 protected:
  pos_type seekoff(off_type off, std::ios_base::seekdir dir,
      std::ios_base::openmode mode) override {
    if (dir == std::ios_base::beg) off -= begin_;
    const off_type pos = std::stringbuf::seekoff(off, dir, mode);
    return pos == off_type(-1) ? pos_type(pos) : pos_type(pos + begin_);
  }
  pos_type seekpos(pos_type pos, std::ios_base::openmode mode) override {
    return seekoff(off_type(pos), std::ios_base::beg, mode);
  }
 private:
  const off_type begin_ = 3000000000;
};

struct LargeTest {
  std::string name;
  std::shared_ptr<LargeTest> create(std::istream& istr) const {
    auto obj = std::make_shared<LargeTest>();
    istr >> obj->name;
    return obj;
  }
};

TEST(Serialize, template_deserialize_beyond_2GB) {
  std::map<std::string, std::shared_ptr<LargeTest> > map;
  map["LargeTest"] = std::make_shared<LargeTest>();
  LargeBuffer buffer("first LargeTest last");
  std::istream istr(&buffer);
  std::string word;
  istr >> word;
  EXPECT_GT(static_cast<int64_t>(istr.tellg()), 3000000000);
  EXPECT_EQ("LargeTest", template_deserialize(map, istr, true)->name);
  istr >> word;
  EXPECT_EQ("last", word);
}

TEST(Serialize, shared_ptr) {
  std::vector<std::vector<std::shared_ptr<Checkpoint> > > vec(2), vec2;
  vec[1] = {nullptr, MakeCheckpoint({{"hours_per", "3"}})};
  std::stringstream ss;
  feasst_serialize(vec, ss);
  feasst_serialize_sp(std::make_shared<double>(2.5), ss);
  feasst_serialize_sp(std::make_shared<int>(4), ss);
  feasst_serialize_sp(std::shared_ptr<int>(), ss);
  feasst_deserialize(&vec2, ss);
  ASSERT_EQ(2, vec2.size());
  EXPECT_TRUE(vec2[0].empty());
  ASSERT_EQ(2, vec2[1].size());
  EXPECT_FALSE(vec2[1][0]);
  ASSERT_TRUE(vec2[1][1]);
  EXPECT_EQ(3, vec2[1][1]->num_hours());
  std::shared_ptr<double> dbl;
  feasst_deserialize_sp(&dbl, ss);
  EXPECT_EQ(2.5, *dbl);
  std::shared_ptr<int> integer;
  feasst_deserialize_sp(&integer, ss);
  EXPECT_EQ(4, *integer);
  feasst_deserialize_sp(&integer, ss);
  EXPECT_FALSE(integer);
}

TEST(Serialize, empty_string) {
  const argtype args = {{"a", "x"}, {"b", ""}};
  std::stringstream ss;
  feasst_serialize(args, ss);
  argtype args2;
  feasst_deserialize(&args2, ss);
  EXPECT_EQ(args, args2);
  feasst_serialize(std::string(), ss);
  std::string str = "previous";
  feasst_deserialize(&str, ss);
  EXPECT_TRUE(str.empty());
}

TEST(Serialize, arglist) {
  const arglist& args = {{{"hi", {{"0", "12"}}}}};
  std::stringstream ss;
  feasst_serialize(args, ss);
  EXPECT_EQ(ss.str(), "1 1 hi 1 1 0 1 12 ");
  arglist args2;
  feasst_deserialize(&args2, ss);
  //INFO(str(args2));
  EXPECT_EQ(args2[0].first, "hi");
  EXPECT_EQ(args2[0].second["0"], "12");
}

}  // namespace feasst
