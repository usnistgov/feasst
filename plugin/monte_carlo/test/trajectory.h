#ifndef FEASST_MONTE_CARLO_TEST_TRAJECTORY_H_
#define FEASST_MONTE_CARLO_TEST_TRAJECTORY_H_

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "math/include/euler.h"
#include "configuration/include/domain.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "configuration/include/configuration.h"
#include "system/include/system.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/trial.h"
#include "monte_carlo/include/trial_factory.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/check_energy.h"

namespace feasst {

/// Combine the bits of a value with a hash (FNV-1a).
template <typename T>
void hash_bits(const T value, uint64_t * hash) {
  unsigned char bytes[sizeof(T)];
  std::memcpy(bytes, &value, sizeof(T));
  for (const unsigned char byte : bytes) {
    *hash = (*hash ^ byte)*1099511628211ULL;
  }
}

/// Return a hash of the energies, domains, and every site including ghosts.
inline uint64_t trajectory_hash(const MonteCarlo& mc) {
  uint64_t hash = 14695981039346656037ULL;
  for (int ic = 0; ic < mc.system().num_configurations(); ++ic) {
    hash_bits(mc.criteria().current_energy(ic), &hash);
    const Configuration& config = mc.system().configuration(ic);
    for (int dim = 0; dim < config.dimension(); ++dim) {
      hash_bits(config.domain().side_length(dim), &hash);
    }
    for (int ip = 0; ip < config.particles().num(); ++ip) {
      const Particle& part = config.select_particle(ip);
      hash_bits(config.is_ghost(ip), &hash);
      hash_bits(part.type(), &hash);
      for (int is = 0; is < part.num_sites(); ++is) {
        hash_bits(config.select_site_type(ip, is), &hash);
        hash_bits(config.select_site_is_physical(ip, is), &hash);
        for (int dim = 0; dim < config.dimension(); ++dim) {
          hash_bits(config.select_site_coord(ip, is, dim), &hash);
        }
        hash_bits(config.select_site_euler(ip, is).phi(), &hash);
        hash_bits(config.select_site_euler(ip, is).theta(), &hash);
        hash_bits(config.select_site_euler(ip, is).psi(), &hash);
      }
    }
  }
  return hash;
}

/// Attempt trials, and check the Configurations every 10 trials.
inline void attempt_and_check(const int num_trials, MonteCarlo * mc) {
  for (int trial = 0; trial < num_trials; trial += 10) {
    mc->attempt(10);
    for (int ic = 0; ic < mc->system().num_configurations(); ++ic) {
      mc->system().configuration(ic).check();
    }
  }
}

/**
  Test that a simulation follows the same trajectory as when the expected
  energies (one for each Configuration) were recorded.
  Use RandomModulo, which gives the same numbers with all standard libraries.

  In addition, test that
  - the energy is consistent throughout (CheckEnergy).
  - the Configuration is consistent throughout (Configuration::check).
  - every trial is accepted at least once, so that it changes the Configuration.
  - a checkpoint from the middle continues with exactly the same trajectory.

  The expected energies are compared within a tolerance, because round-off
  depends on the compiler. For refactors that should not change even the
  round-off, compare the printed lines before and after with the same compiler:

    ./bin/unittest --gtest_filter=Trajectory.* | grep "^trajectory"
 */
inline void test_trajectory(const std::string& name, MonteCarlo * mc,
    const int num_trials, const std::vector<double>& expected_energy,
    /// Set to false for tables, which are not restored from a checkpoint.
    const bool test_restart = true) {
  mc->add(MakeCheckEnergy({{"trials_per_update", "10"},
                           {"tolerance", "1e-7"}}));
  attempt_and_check(num_trials/2, mc);
  std::stringstream ss;
  mc->serialize(ss);
  attempt_and_check(num_trials/2, mc);
  const uint64_t hash = trajectory_hash(*mc);
  if (test_restart) {
    MonteCarlo restart(ss);
    attempt_and_check(num_trials/2, &restart);
    EXPECT_EQ(hash, trajectory_hash(restart)) << name;
  }

  for (int trial = 0; trial < mc->trials().num(); ++trial) {
    EXPECT_GT(mc->trial(trial).num_success(), 0) << name << " trial " << trial
      << " " << mc->trial(trial).class_name();
  }
  ASSERT_EQ(static_cast<int>(expected_energy.size()),
            mc->system().num_configurations());
  for (int ic = 0; ic < mc->system().num_configurations(); ++ic) {
    const Configuration& config = mc->system().configuration(ic);
    const double energy = mc->criteria().current_energy(ic);
    EXPECT_NEAR(expected_energy[ic], energy, 1e-7) << name;
    printf("trajectory %s config %d particles %d ghosts %d energy %.15g "
           "hash %016llx\n", name.c_str(), ic, config.num_particles(),
           config.particles().num() - config.num_particles(), energy,
           static_cast<unsigned long long>(hash));
  }
}

}  // namespace feasst

#endif  // FEASST_MONTE_CARLO_TEST_TRAJECTORY_H_
