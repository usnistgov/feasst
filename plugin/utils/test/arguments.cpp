#include "utils/test/utils.h"
#include "utils/include/utils.h"
#include "utils/include/arguments_extra.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"

namespace feasst {

class TestArgs {
 public:
  TestArgs(argtype args = argtype()) : TestArgs(&args) {
    feasst_check_all_used(args);
  }
  TestArgs(argtype * args) {
    key1_ = str("strkey", args);
    dblekey_ = dble("dblekey", args);
    intkey_ = integer("intkey", args);
    boolkey_ = boolean("boolkey", args, false);
  }
 private:
  std::string key1_;
  double dblekey_;
  int intkey_;
  bool boolkey_;
};

TEST(Arguments, args) {
  TestArgs({{"strkey", "val1"}, {"dblekey", "0.2"}, {"intkey", "-15"},
            {"boolkey", "true"}});
  TestArgs({{"strkey", "val1"}, {"dblekey", "0.2"}, {"intkey", "-15"}});
  TRY(
    TestArgs({{"strkey", "val1"}, {"dblekey", "0.2"}});
    CATCH_PHRASE("key(intkey) is required for args but not found");
  );
  argtype args;
  EXPECT_EQ(str("yo", &args, "hi"), "hi");
  EXPECT_FALSE(used("yo", args));
  args = {{"key1", "val1"}};
  EXPECT_TRUE(used("key1", args));
  EXPECT_EQ(1, args.size());
  str("key1", &args);
  feasst_check_all_used(args);
}


TEST(Arguments, integer) {
  argtype args = {{"key1", "val1"}};
  TRY(
    integer("key1", &args);
    CATCH_PHRASE("was expected to be an integer");
  );
  args = {{"key1", "1.1"}};
  TRY(
    integer("key1", &args);
    CATCH_PHRASE("was expected to be an integer");
  );
  args = {{"key1", "1"}};
  integer("key1", &args);
}

TEST(Arguments, dble) {
  argtype args = {{"key1", "mymypie"}};
  TRY(
    dble("key1", &args);
    CATCH_PHRASE("was expected to be a double precision number");
  );
  args = {{"key1", "3.1415"}};
  EXPECT_NEAR(3.1415, dble("key1", &args), NEAR_ZERO);
}

//TEST(Arguments, arglist) {
//  arglist argls = {{ {"set1", {{"key1", "val1"}} },
//                             {"set2", {{"key2", "val2"}} } }};
//  auto set = argls.find("set2");
//  auto pair = set->second.find("key2");
//  EXPECT_NE(set->second.end(), pair);
//  EXPECT_TRUE(pair->second == "val2");
//}

TEST(Arguments, boolean) {
  for (const std::string arg : {"1", "true", "True"}) {
    argtype args = {{"bananas", arg}};
    EXPECT_TRUE(boolean("bananas", &args));
  }
}

//TEST(Arguments, parse) {
//  arglist args = {{{"Random", {{"seed", "time"}}}}};
//  EXPECT_EQ(1, args.size());
//  argtype random_args = get("Random", &args);
//  EXPECT_EQ(0, args.size());
//  EXPECT_EQ(1, random_args.size());
//  EXPECT_EQ("time", str("seed", &random_args));
//  EXPECT_EQ(0, random_args.size());
//}

TEST(Arguments, str) {
  argtype arg = {{"hi", "you"}};
  EXPECT_EQ("hi=you", str(arg));
  arglist args = {{{"major_key1", {{"minor_key1", "value1"}}}}};
  EXPECT_EQ("{{{\"major_key1\",minor_key1=value1},}}", str(args));
}

TEST(Utils, find_in_list) {
  arglist args = {{
    {"major_key", {{"minor_key", "value1"}}},
    {"major_key2", {{"minor_key2", "value2"}, {"minor_key3", "value3"}}}
  }};
  int find = -1;
  find_in_list(std::string("major_key2"), args, &find);
  EXPECT_EQ(1, find);
  // DEBUG(str(args));
  replace_value("value3", "value[sim_index]", &args);
  EXPECT_EQ(str(args), "{{{\"major_key\",minor_key=value1},{\"major_key2\",minor_key2=value2 minor_key3=value[sim_index]},}}");
  replace_in_value("[sim_index]", "5", &args);
  EXPECT_EQ(str(args), "{{{\"major_key\",minor_key=value1},{\"major_key2\",minor_key2=value2 minor_key3=value5},}}");
}

TEST(Arguments, line_to_argtype) {
  argtype args = line_to_argtype("key1=val1 key2=val2");
  argtype expected = {{"key1", "val1"}, {"key2", "val2"}};
  EXPECT_EQ(args, expected);
}

TEST(Arguments, parse_dimensional) {
  argtype args = {{"x0", "1"}, {"x1", "2"}};
  std::vector<double> dat = parse_dimensional("x", &args, 4);
  EXPECT_EQ(args.size(), 0);
  EXPECT_EQ(dat.size(), 2);
  EXPECT_EQ(dat[0], 1);
  EXPECT_EQ(dat[1], 2);
}

TEST(Arguments, parse_line) {
  std::pair<std::string, argtype> parsed;
  // deprecated old interface style
  parsed = parse_line("Configuration cubic_box_length 12 particle_type lj.txt ", NULL, NULL);
  EXPECT_EQ("Configuration", parsed.first);
  EXPECT_EQ(parsed.second.find("cubic_box_length")->first, "cubic_box_length");
  EXPECT_EQ(parsed.second.find("cubic_box_length")->second, "12");
  EXPECT_EQ(parsed.second.find("particle_type")->first, "particle_type");
  EXPECT_EQ(parsed.second.find("particle_type")->second, "lj.txt");

  parsed = parse_line("Configuration cubic_box_length=12=5 particle_type=lj.txt ", NULL, NULL);
  EXPECT_EQ("Configuration", parsed.first);
  EXPECT_EQ(parsed.second.find("cubic_box_length")->first, "cubic_box_length");
  EXPECT_EQ(parsed.second.find("cubic_box_length")->second, "12=5");
  EXPECT_EQ(parsed.second.find("particle_type")->first, "particle_type");
  EXPECT_EQ(parsed.second.find("particle_type")->second, "lj.txt");
}

TEST(Arguments, parse_mcs_for) {
  std::stringstream ss;
  ss << "For [len]=8,9\nFor [pt]=lj,atom\nConfiguration cubic_box_length [len] particle_type [pt].txt\nEndFor\nEndFor";
  std::vector<arglist> mcs = parse_mcs(ss);
  for (const auto& lp : mcs[0]) {
    EXPECT_EQ(lp.first, "Configuration");
  }
  EXPECT_EQ(mcs[0][0].second["cubic_box_length"], "8");
  EXPECT_EQ(mcs[0][1].second["cubic_box_length"], "8");
  EXPECT_EQ(mcs[0][2].second["cubic_box_length"], "9");
  EXPECT_EQ(mcs[0][3].second["cubic_box_length"], "9");
  EXPECT_EQ(mcs[0][0].second["particle_type"], "lj.txt");
  EXPECT_EQ(mcs[0][1].second["particle_type"], "atom.txt");
  EXPECT_EQ(mcs[0][2].second["particle_type"], "lj.txt");
  EXPECT_EQ(mcs[0][3].second["particle_type"], "atom.txt");
  //DEBUG(mcs[0][0].first << " : " << feasst_str(mcs[0][0].second));
  TRY(
    std::stringstream ss2;
    ss2 << "For [obj]=Configuration,8";
    parse_mcs(ss2);
    CATCH_PHRASE("Found a For without a corresponding EndFor");
  );
  TRY(
    std::stringstream ss2;
    ss2 << "For [var1]:[var2]=0:1,2:3,4\nEndFor";
    parse_mcs(ss2);
    CATCH_PHRASE("did not equal the number of given");
  );
  TRY(
    std::stringstream ss2;
    ss2 << "For var1:[var2]=0:1,2:4\nEndFor";
    parse_mcs(ss2);
    CATCH_PHRASE("should begin with a ");
  );
  TRY(
    std::stringstream ss2;
    ss2 << "For [var1:[var2]=0:1,2:4\nEndFor";
    parse_mcs(ss2);
    CATCH_PHRASE("should end with a ");
  );
}

TEST(Arguments, parse_mcs_for_if) {
  std::stringstream ss;
  ss << "For [len]=8,9\nIf defined=?hi\nRemove\nElse\nConfiguration cubic_box_length [len] particle_type lj.txt\nEndIf\nEndFor";
  std::vector<arglist> mcs = parse_mcs(ss);
  for (const auto& lp : mcs[0]) {
    EXPECT_EQ(lp.first, "Remove");
  }
  std::stringstream ss2;
  ss2 << "For [len]=8,9\nIf defined=?\nRemove\nElse\nConfiguration cubic_box_length [len] particle_type lj.txt\nEndIf\nEndFor";
  mcs = parse_mcs(ss2);
  for (const auto& lp : mcs[0]) {
    EXPECT_EQ(lp.first, "Configuration");
  }
  std::stringstream ss3;
  ss3 << "For [len]:[pt]=8:?8,9:?\nConf [len]=[pt]\nEndFor";
  mcs = parse_mcs(ss3);
  EXPECT_EQ(static_cast<int>(mcs.size()), 1);
  EXPECT_EQ(static_cast<int>(mcs[0].size()), 2);
  EXPECT_EQ(mcs[0][0].first, "Conf");
  EXPECT_EQ(str(mcs[0][0].second), "8=8");
  EXPECT_EQ(mcs[0][1].first, "Conf");
  EXPECT_EQ(str(mcs[0][1].second), "9=?");
  std::stringstream ss4;
  ss4 << "For [cutoff]:[xyz]=28.741260651153034:?,14:?\n\
Let [Config]=Configuration particle_type=trappe:/feasst/particle/ethane.txt cutoff=[cutoff]\n\
If defined=?[xyz]\n\
[Config] xyz_file=?[xyz]\n\
Else\n\
[Config] cubic_side_length=?71.85315162788258\n\
Endif\n\
Endfor";
  mcs = parse_mcs(ss4);
}

TEST(Arguments, IF) {
  TRY(
    std::stringstream ss;
    ss << "If defined=?";
    parse_mcs(ss);
    CATCH_PHRASE("If without a corresponding EndIf");
  );
  TRY(
    std::stringstream ss;
    ss << "If defined=?\nEndIf\nEndIf";
    parse_mcs(ss);
    CATCH_PHRASE("EndIf without a corresponding If");
  );
  TRY(
    std::stringstream ss;
    ss << "Else\nEndIf";
    parse_mcs(ss);
    CATCH_PHRASE("Else without a corresponding If");
  );
  std::stringstream ss;
  ss << "If defined=?\nNot\nElse\nTrue\nEndIf";
  std::vector<arglist> list = parse_mcs(ss);
  EXPECT_EQ("True", list[0][0].first);
  std::stringstream ss2;
  ss2 << "If defined=?Yes\nNot\nElse\nTrue\nEndIf";
  list = parse_mcs(ss2);
  EXPECT_EQ("Not", list[0][0].first);
  std::stringstream ss3;
  ss3 << "If undefined=?Yes\nNot\nElse\nTrue\nEndIf";
  list = parse_mcs(ss3);
  EXPECT_EQ("True", list[0][0].first);
  std::stringstream ss4;
  ss4 << "Let [var]=hi\nIf [var]=hi\nTrue\nEndIf";
  list = parse_mcs(ss4);
  EXPECT_EQ("True", list[0][0].first);
}

TEST(Arguments, nested_IF) {
  // each If is either defined (?y) or not (?)
  for (const std::string outer : {"?y", "?"}) {
    for (const std::string inner : {"?y", "?"}) {
      const std::string nested = "If defined=" + inner + "\nC\nElse\nD\nEndIf\n";
      const std::string in = inner == "?y" ? "C" : "D";
      std::stringstream ss;
      ss << "If defined=" << outer << "\nA\nElse\n" << nested << "EndIf";
      std::vector<arglist> list = parse_mcs(ss);
      ASSERT_EQ(1, list[0].size());
      EXPECT_EQ(outer == "?y" ? "A" : in, list[0][0].first);
      std::stringstream ss2;
      ss2 << "If defined=" << outer << "\n" << nested << "Else\nB\nEndIf";
      list = parse_mcs(ss2);
      ASSERT_EQ(1, list[0].size());
      EXPECT_EQ(outer == "?y" ? in : "B", list[0][0].first);
    }
  }
  // an inner If without an Else, inside of an Else.
  std::stringstream ss3;
  ss3 << "If defined=?\nA\nElse\nIf defined=?y\nB\nEndIf\nEndIf";
  std::vector<arglist> list = parse_mcs(ss3);
  ASSERT_EQ(1, list[0].size());
  EXPECT_EQ("B", list[0][0].first);
  // a false comparison does not use the condition of the outer If.
  std::stringstream ss4;
  ss4 << "If defined=?y\nIf 1=2\nWrong\nEndIf\nEndIf";
  EXPECT_EQ(0, parse_mcs(ss4)[0].size());
}

TEST(Arguments, repeated_variable) {
  std::stringstream ss;
  ss << "Let [s]=run\nFor [i]=1,2\nA a=[s][i].txt b=[s][i]_[i].csv\nEndFor";
  std::vector<arglist> list = parse_mcs(ss);
  ASSERT_EQ(2, list[0].size());
  EXPECT_EQ("a=run1.txt b=run1_1.csv", str(list[0][0].second));
  EXPECT_EQ("a=run2.txt b=run2_2.csv", str(list[0][1].second));
}

TEST(Arguments, Let) {
  std::stringstream ss;
  ss << "Let [hi]=yo\nLet [hi2]=[hi]2\n[hi2]";
  std::vector<arglist> list = parse_mcs(ss);
  EXPECT_EQ("yo2", list[0][0].first);
}

TEST(Arguments, For_without_arguments) {
  TRY(
    std::stringstream ss("For\nA\nEndFor");
    parse_mcs(ss);
    CATCH_PHRASE("For requires one argument");
  );
}

TEST(Arguments, repeated_Let) {
  // an identical Let is allowed, such as with multiple MonteCarlo.
  std::stringstream ss;
  ss << "MonteCarlo\nLet [a]=x\nLet [b]=[a] y=2\nA z=[a]\n"
     << "MonteCarlo\nLet [a]=x\nLet [b]=[a] y=2\nB z=[b]";
  std::vector<arglist> list = parse_mcs(ss);
  ASSERT_EQ(3, list.size());
  ASSERT_EQ(1, list[2].size());
  EXPECT_EQ("B", list[2][0].first);
  EXPECT_EQ("y=2 z=x", str(list[2][0].second));

  // variables in the name of another variable
  std::stringstream ss2;
  ss2 << "Let [i]=1\nLet [a_[i]]=x\nLet [a_[i]]=x\nA z=[a_1]";
  list = parse_mcs(ss2);
  EXPECT_EQ("z=x", str(list[0][0].second));

  TRY(
    std::stringstream ss3("Let [a]=x\nLet [a]=y");
    parse_mcs(ss3);
    CATCH_PHRASE("is already defined with a different value");
  );
}

TEST(Arguments, comments) {
  std::stringstream ss;
  ss << "Write #ok this is a comment";
  std::vector<arglist> list = parse_mcs(ss);
  EXPECT_EQ("Write", list[0][0].first);

  std::stringstream ss2;
  ss2 << "# one # two\n # one # two\nWrite a=b # one # two=2 ## three\nWrite c=d#";
  list = parse_mcs(ss2);
  ASSERT_EQ(2, list[0].size());
  EXPECT_EQ("a=b", str(list[0][0].second));
  EXPECT_EQ("c=d", str(list[0][1].second));
}

}  // namespace feasst
