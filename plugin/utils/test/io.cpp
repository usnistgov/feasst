#include "utils/test/utils.h"
#include "utils/include/io.h"
#include "utils/include/serialize.h"

namespace feasst {

TEST(IO, split) {
  std::vector<std::string> str = split("This is a string");
  EXPECT_EQ(4, str.size());
  EXPECT_EQ("This", str[0]);
  EXPECT_EQ("is", str[1]);
  EXPECT_EQ("a", str[2]);
  EXPECT_EQ("string", str[3]);

  str = split("This,is,a,string,", ',');
  EXPECT_EQ(4, str.size());
  EXPECT_EQ("This", str[0]);
  EXPECT_EQ("is", str[1]);
  EXPECT_EQ("a", str[2]);
  EXPECT_EQ("string", str[3]);

  str = split("This is a string", ',');
  EXPECT_EQ(1, str.size());
  EXPECT_EQ("This is a string", str[0]);
}

TEST(IO, trim) {
  const char* f = "/my/path/to/file";
  std::string fs = trim("/", f);
  EXPECT_EQ(0, fs.compare("file"));

  const char* f2 = "file";
  fs.assign(trim("/", f2));
  EXPECT_EQ(0, fs.compare("file"));

  const char* f3 = "/home/username/feasst/particle/cg7mabaniso.json";
  EXPECT_EQ("json", trim(".", f3));

  // now find the path by trimming from right (3rd flag 0) instead of the left
  EXPECT_EQ("/home/username/feasst/particle/", trim("/", f3, 0));
}

TEST(IO, serialize) {
  std::vector<double> vec2, vec = {0, 1234.203467642396097823666};
  std::stringstream ss;
  feasst_serialize(vec, ss);
  feasst_deserialize(&vec2, ss);
  EXPECT_EQ(vec, vec2);
}

TEST(IO, serialize_string) {
  std::string str("12bananas");
  std::stringstream ss;
  feasst_serialize(str, ss);
  feasst_serialize(str, ss);
  std::string str2;
  feasst_deserialize(&str2, ss);
  feasst_deserialize(&str2, ss);
  EXPECT_EQ(str, str2);
  EXPECT_EQ(str, "12bananas");
  TRY(
    std::string str3("12 bananas");
    feasst_serialize(str3, ss);
    CATCH_PHRASE("no spaces");
  );
}

TEST(IO, str) {
  std::map<std::string, std::string> mp = {{"hi","you"},{"well","hello"},};
  EXPECT_EQ(str(mp), "hi=you well=hello");
}

TEST(IO, is_found_in) {
  EXPECT_TRUE(is_found_in("lets see if you can find this", "this"));
  EXPECT_FALSE(is_found_in("empty", "this"));
}

TEST(IO, replace_all) {
  std::string str = "[s]_[s].txt";
  EXPECT_TRUE(replace_all("[s]", "1", &str));
  EXPECT_EQ("1_1.txt", str);
  EXPECT_FALSE(replace_all("[s]", "1", &str));
  str = "aba";
  EXPECT_TRUE(replace_all("a", "aa", &str));
  EXPECT_EQ("aabaa", str);
}

TEST(IO, str_to_number) {
  EXPECT_EQ(12, str_to_int("12"));
  EXPECT_EQ(-12, str_to_int(" -12 \r"));
  EXPECT_EQ(5, str_to_int("5.0"));
  EXPECT_EQ(1000000, str_to_int("1e6"));
  EXPECT_EQ(9007199254740993, str_to_int64("9007199254740993"));
  EXPECT_EQ(1.5, str_to_double("1.5"));
  EXPECT_EQ(-1500, str_to_double(" -1.5e3 \r"));
  for (const std::string junk : {"12abc", "1,000", "5,6", "1.5abc", "1 2", "300K", ""}) {
    TRY(
      str_to_int(junk);
      CATCH_PHRASE("was expected to be an integer");
    );
    TRY(
      str_to_double(junk);
      CATCH_PHRASE("was expected to be a double precision number");
    );
  }
  // site type names in FileXYZ
  for (const std::string name : {"C", "He", "methyl", "2H", "1a", "1.5", "1e30"}) {
    EXPECT_EQ(-1, str_to_int(name, false));
  }
  EXPECT_EQ(2, str_to_int("2", false));
}

TEST(IO, sized_int_to_str) {
  EXPECT_EQ("01", sized_int_to_str(1, 16));
}

}  // namespace feasst
