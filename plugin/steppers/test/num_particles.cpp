#include "utils/test/utils.h"
#include "math/include/accumulator.h"
#include "math/include/constants.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/num_particles.h"

namespace feasst {

std::shared_ptr<MonteCarlo> num_particles_mc(const std::string group) {
  return MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "20"},
      {"particle_type", "lj:../particle/lj.txt,trimer:../particle/trimer.txt"},
      {"add_num_lj_particles", "3"}, {"add_num_trimer_particles", "2"},
      {"group", "tri"}, {"tri_particle_type", "trimer"}}},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}}},
    {"Metropolis", {{}}},
    {"NumParticles", {{"group", group}, {"trials_per_write", "1"},
      {"output_file", "tmp/num_particles_group.txt"}}},
  }}, true);
}

TEST(NumParticles, group) {
  auto mc = num_particles_mc("tri");
  mc->attempt(2);
  const auto& num = mc->analyze(0).accumulator();
  EXPECT_NEAR(2., num.average(), NEAR_ZERO);
  auto mc2 = test_serialize_unique(*mc);
}

TEST(NumParticles, group_index_is_error) {
  TRY(
    auto mc = num_particles_mc("1");
    mc->attempt(1);
    CATCH_PHRASE("not an index");
  );
}

}  // namespace feasst
