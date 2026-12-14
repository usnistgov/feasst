#include <unistd.h>  // symlink
#include <cstdio>
#include <fstream>
#include "utils/test/utils.h"
#include "utils/include/checkpoint.h"

namespace feasst {

// If this test fails, it may be optimizing the product calculation too quickly
// to checkpoint.
TEST(Checkpoint, init) {
  Checkpoint check({{"checkpoint_file", "tmp/checkpoint"}, {"hours_per", "1e-7"} });
  double prod = 1;
  for (int i = 0; i < 1000; ++i) {
    prod *= i;
    check.check(check);
  }
  std::stringstream ss;
  check.serialize(ss);
  Checkpoint check2(ss);
  EXPECT_EQ(check2.num_hours(), 1e-7);
  test_serialize(check);

  check2.write(check2);
  Checkpoint check3;
  MakeCheckpoint({{"checkpoint_file", "tmp/checkpoint"}})->read(&check3);
  EXPECT_EQ(check3.num_hours(), 1e-7);
}

TEST(Checkpoint, writes_per_backup) {
  for (const int per : {1, 3}) {
    const std::string name = "tmp/checkpoint_per_backup";
    for (const std::string end : {"", ".bak", "0", "1", "2", "3", "4", "5", "6"}) {
      std::remove((name + end).c_str());
    }
    // num_hours < 0 writes every check.
    auto check = MakeCheckpoint({{"checkpoint_file", name}, {"hours_per", "-1"},
      {"writes_per_backup", str(per)}});
    for (int write = 1; write <= 7; ++write) {
      check->check(*check);
      const int num_backup = (write - 1)/per;
      for (int backup = 0; backup < 7; ++backup) {
        EXPECT_EQ(backup < num_backup, file_exists(name + str(backup)));
      }
      // restart from file does not change when backups are created.
      auto restart = std::make_shared<Checkpoint>();
      check->read(restart.get());
      check = restart;
    }
    EXPECT_FALSE(file_exists(name + ".bak"));
  }
}

TEST(Checkpoint, bak) {
  for (const int per : {0, -1}) {
    const std::string name = "tmp/checkpoint_bak";
    for (const std::string end : {"", ".bak", "0"}) {
      std::remove((name + end).c_str());
    }
    argtype args = {{"checkpoint_file", name}, {"hours_per", "-1"}};
    if (per != 0) args["writes_per_backup"] = str(per);
    auto check = MakeCheckpoint(args);
    for (int write = 0; write < 3; ++write) {
      check->check(*check);
      check->write(*check);
    }
    EXPECT_TRUE(file_exists(name));
    EXPECT_FALSE(file_exists(name + ".bak"));  // -1 is deprecated
    EXPECT_FALSE(file_exists(name + "0"));
  }
}

// A failed write must not change the existing checkpoint or backups.
TEST(Checkpoint, full_disk) {
  if (!file_exists("/dev/full")) return;
  const std::string name = "tmp/checkpoint_full_disk";
  for (const std::string end : {"", ".bak", ".tmp", "0", "1"}) {
    std::remove((name + end).c_str());
  }
  Checkpoint check({{"checkpoint_file", name}, {"hours_per", "-1"},
                    {"writes_per_backup", "1"}});
  check.check(check);
  EXPECT_TRUE(file_exists(name));
  EXPECT_FALSE(file_exists(name + ".tmp"));
  std::stringstream before, after;
  check.serialize(before);

  // writing to /dev/full fails as if the disk is full.
  ASSERT_EQ(0, symlink("/dev/full", (name + ".tmp").c_str()));
  check.check(check);
  check.serialize(after);
  EXPECT_EQ(before.str(), after.str());
  EXPECT_FALSE(file_exists(name + "0"));
  EXPECT_FALSE(file_exists(name + ".tmp"));
  Checkpoint restart;
  check.read(&restart);
  EXPECT_EQ(-1, restart.num_hours());

  // continue after space is available.
  check.check(check);
  EXPECT_TRUE(file_exists(name));
  EXPECT_TRUE(file_exists(name + "0"));
  EXPECT_FALSE(file_exists(name + "1"));
}

TEST(Checkpoint, deserialize_version_223) {
  std::stringstream ss("223 1 tmp/checkpoint 2 -1 5 3 7 ");
  Checkpoint check(ss);
  EXPECT_EQ(2, check.num_hours());
  int next;
  ss >> next;
  EXPECT_EQ(7, next);
}

TEST(Checkpoint, serialize_without_file) {
  test_serialize(Checkpoint(argtype({{"num_hours_terminate", "1"}})));  // deprecated name
}

}  // namespace feasst
