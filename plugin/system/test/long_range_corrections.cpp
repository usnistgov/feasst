#include <cmath>
#include <vector>
#include "utils/test/utils.h"
#include "configuration/include/domain.h"
#include "configuration/test/config_utils.h"
#include "system/include/long_range_corrections.h"
#include "system/include/model_empty.h"
#include "configuration/include/select.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "math/include/constants.h"

namespace feasst {

TEST(LongRangeCorrections, LRC) {
  Configuration config = two_particle_configuration();
  ModelEmpty empty;
  LongRangeCorrections lrc;
  lrc.precompute(&config, config.get_model_params());
  empty.compute(&config, &lrc);
  const double pe_lrc = (8./3.)*PI*std::pow(config.num_particles(), 2)/config.domain().volume()
    *((1./3.)*std::pow(3, -9) - std::pow(3, -3));
  EXPECT_NEAR(pe_lrc, lrc.energy(), NEAR_ZERO);

  auto visit = test_serialize<LongRangeCorrections, VisitModel>(lrc);
  empty.compute(&config, visit.get());
  EXPECT_NEAR(visit->energy(), lrc.energy(), NEAR_ZERO);
}

TEST(LongRangeCorrections, many_types) {
  auto config = MakeConfiguration({{"cubic_side_length", "8.5"},
    {"particle_type", "atom:../particle/atom_new.txt,lj:../particle/lj_new.txt"},
    {"add_num_atom_particles", "4"},
    {"add_num_lj_particles", "3"}});
  ModelEmpty empty;
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  empty.compute(config.get(), &lrc);
  const double pe_lrc = (8./3.)*PI*std::pow(config->num_particles(), 2)/config->domain().volume()
    *((1./3.)*std::pow(3, -9) - std::pow(3, -3));
  EXPECT_NEAR(pe_lrc, lrc.energy(), NEAR_ZERO);

  auto visit = test_serialize<LongRangeCorrections, VisitModel>(lrc);
  empty.compute(config.get(), visit.get());
  EXPECT_NEAR(visit->energy(), lrc.energy(), NEAR_ZERO);
}

// The energy as computed before the prefactors were stored, with all pairs
// of types in the same order.
double reference_energy(const Configuration& config, const int type1,
                        const int type2) {
  const ModelParams& params = config.model_params();
  const double epsilon = params.select("epsilon").mixed_values()[type1][type2];
  const double sigma = params.select("sigma").mixed_values()[type1][type2];
  const double cutoff = params.select("cutoff").mixed_values()[type1][type2];
  if (std::abs(cutoff) < NEAR_ZERO || std::abs(epsilon) < NEAR_ZERO) {
    return 0;
  }
  const int r_index = params.index("mie_lambda_r");
  const int a_index = params.index("mie_lambda_a");
  if (r_index == -1 || a_index == -1) {
    const double prefactor = epsilon*(8./3.)*PI*std::pow(sigma, 3)*
      ((1./3.)*std::pow(sigma/cutoff, 9) - std::pow(sigma/cutoff, 3));
    return prefactor/config.domain().volume();
  }
  const double n = params.select(r_index).mixed_values()[type1][type2];
  const double m = params.select(a_index).mixed_values()[type1][type2];
  double prefactor = n/(n-m)*std::pow(n/m, m/(n-m));
  prefactor *= 2.*epsilon*PI*std::pow(sigma, 3)/(m-3)*
    (((m-3.)/(n-3.))*std::pow(sigma/cutoff, n-3) - std::pow(sigma/cutoff, m-3));
  return prefactor/config.domain().volume();
}

double reference_lrc(const Configuration& config, const int group_index) {
  std::vector<int> num;
  config.num_sites_of_type(group_index, &num);
  double en = 0;
  for (int type1 = 0; type1 < config.num_site_types(); ++type1) {
    for (int type2 = 0; type2 < config.num_site_types(); ++type2) {
      en += static_cast<double>(num[type1])*num[type2]*
            reference_energy(config, type1, type2);
    }
  }
  return en;
}

double reference_lrc(const Configuration& config, const Select& selection,
                     const int group_index) {
  std::vector<int> num;
  config.num_sites_of_type(group_index, &num);
  std::vector<int> sel;
  config.num_sites_of_type(selection, &sel);
  double en = 0.;
  double factor = -1;
  if (selection.trial_state() == 3) {
    factor = 1.;
  }
  for (int type1 = 0; type1 < config.num_site_types(); ++type1) {
    const double num_type1 = num[type1];
    const double num_type1_sel = sel[type1];
    for (int type2 = 0; type2 < config.num_site_types(); ++type2) {
      const double num_type2 = num[type2];
      const double num_type2_sel = sel[type2];
      en += (num_type1*num_type2_sel +
             num_type1_sel*num_type2 +
             factor*num_type1_sel*num_type2_sel)
        *reference_energy(config, type1, type2);
    }
  }
  return en;
}

// The same as the reference to within round-off. The terms are added in the
// same order, but a compiler may contract them differently (e.g., into fused
// multiply-adds with GCC and -march=native), which changes the last bits.
void expect_same_energy(const double expected, const double actual) {
  EXPECT_NEAR(expected, actual, 1e-14*std::abs(expected));
}

// Compare whole configurations and selections in each trial state against
// the reference.
void expect_same_lrc(Configuration * config, LongRangeCorrections * lrc,
                     const int group_index) {
  ModelEmpty empty;
  empty.compute(config->model_params(), group_index, config, lrc);
  EXPECT_NE(0., lrc->energy());
  expect_same_energy(reference_lrc(*config, group_index), lrc->energy());
  for (int part = 0; part < config->num_particles(); ++part) {
    for (const int state : {0, 1, 2, 3}) {
      Select select;
      select.add_particle(config->select_particle(part), part);
      select.set_trial_state(state);
      empty.compute(config->model_params(), select, group_index, config, lrc);
      expect_same_energy(reference_lrc(*config, select, group_index),
                         lrc->energy());
    }
  }
  // a selection of more than one particle, and of one site
  Select two;
  two.add_particle(config->select_particle(0), 0);
  two.add_particle(config->select_particle(2), 2);
  two.set_trial_state(2);
  empty.compute(config->model_params(), two, group_index, config, lrc);
  EXPECT_NE(0., lrc->energy());
  expect_same_energy(reference_lrc(*config, two, group_index), lrc->energy());
  Select site;
  site.add_site(1, 0);
  site.set_trial_state(3);
  empty.compute(config->model_params(), site, group_index, config, lrc);
  expect_same_energy(reference_lrc(*config, site, group_index), lrc->energy());
}

TEST(LongRangeCorrections, same_as_all_pairs) {
  auto config = MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "spce:../particle/spce_new.txt,"
                      "lj:../particle/lj_new.txt,"
                      "chain:../particle/chain10_3types.txt"},
    {"add_num_spce_particles", "3"},
    {"add_num_lj_particles", "2"},
    {"add_num_chain_particles", "1"},
    {"group", "oxygen"}, {"oxygen_site_type", "O"}});
  EXPECT_GE(config->num_site_types(), 6);
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  for (const int group_index : {0, 1}) {
    expect_same_lrc(config.get(), &lrc, group_index);
  }

  // a change in a mixed parameter
  config->set_model_param("epsilon", 0, 0, 0.123);
  config->set_model_param("sigma", 2, 4, 1.7);
  config->set_model_param("cutoff", 3, 3, 2.1);
  expect_same_lrc(config.get(), &lrc, 0);

  // a change in volume
  config->set_side_lengths(Position({21., 22., 23.}));
  expect_same_lrc(config.get(), &lrc, 0);

  // a serialized copy
  auto lrc2 = test_serialize<LongRangeCorrections, VisitModel>(lrc);
  ModelEmpty empty;
  empty.compute(config.get(), lrc2.get());
  expect_same_energy(reference_lrc(*config, 0), lrc2->energy());
}

TEST(LongRangeCorrections, same_as_all_pairs_mie) {
  auto config = MakeConfiguration({{"cubic_side_length", "30"},
    {"particle_type", "mie:../particle/mie.txt,"
                      "n2:../particle/dimer_mie_N2.txt"},
    {"add_num_mie_particles", "3"},
    {"add_num_n2_particles", "2"}});
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  expect_same_lrc(config.get(), &lrc, 0);
  config->set_model_param("mie_lambda_r", 0, 1, 12.5);
  expect_same_lrc(config.get(), &lrc, 0);
}

// The number of sites of each type is stored for each particle, and counted
// again after the particle changes (with or without finalize).
TEST(LongRangeCorrections, stored_counts) {
  auto config = MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "spce:../particle/spce_new.txt,"
                      "lj:../particle/lj_new.txt,"
                      "chain:../particle/chain10_3types.txt"},
    {"add_num_spce_particles", "3"},
    {"add_num_lj_particles", "2"},
    {"add_num_chain_particles", "1"}});
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  expect_same_lrc(config.get(), &lrc, 0);
  lrc.check(*config);

  // remove a particle, as in System::finalize
  {
    Select select;
    select.add_particle(config->select_particle(1), 1);
    select.set_trial_state(2);
    config->remove_particle(select);
    lrc.finalize(select, config.get());
  }
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);

  // add a particle, which reuses the index of the removed particle
  config->add_particle_of_type(config->particle_name_to_type("spce"));
  {
    const int part = config->newest_particle_index();
    Select select;
    select.add_particle(config->select_particle(part), part);
    select.set_trial_state(3);
    ModelEmpty empty;
    empty.compute(config->model_params(), select, 0, config.get(), &lrc);
    expect_same_energy(reference_lrc(*config, select, 0), lrc.energy());
    lrc.finalize(select, config.get());
  }
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);

  // a selected particle in a rejected trial is not stored
  {
    Select particle;
    particle.add_particle(config->select_particle(5), 5);
    particle.set_trial_state(1);
    Select site;
    site.add_site(5, 0);
    config->set_selection_physical(site, false);
    ModelEmpty empty;
    empty.compute(config->model_params(), particle, 0, config.get(), &lrc);
    expect_same_energy(reference_lrc(*config, particle, 0), lrc.energy());
    config->set_selection_physical(site, true);
  }
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);

  // a site that is no longer physical without finalize is counted again
  Select site;
  site.add_site(5, 2);
  config->set_selection_physical(site, false);
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);
  // the entire group is counted again
  ModelEmpty empty;
  empty.compute(config->model_params(), 0, config.get(), &lrc);
  expect_same_energy(reference_lrc(*config, 0), lrc.energy());
  lrc.check(*config);
  // and a particle is counted again after finalize
  config->set_selection_physical(site, true);
  Select particle;
  particle.add_particle(config->select_particle(5), 5);
  lrc.finalize(particle, config.get());
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);
}

// Compare the selection of each particle in each trial state, without the
// entire configuration (which may count all particles again).
void expect_same_selections(Configuration * config,
                            LongRangeCorrections * lrc) {
  ModelEmpty empty;
  for (int part = 0; part < config->num_particles(); ++part) {
    for (const int state : {0, 1, 2, 3}) {
      Select select;
      select.add_particle(config->select_particle(part), part);
      select.set_trial_state(state);
      empty.compute(config->model_params(), select, 0, config, lrc);
      expect_same_energy(reference_lrc(*config, select, 0), lrc->energy());
    }
  }
}

// Changes of particles that are not selected, without finalize (e.g., in an
// earlier stage of a trial), are counted again from their revisions.
TEST(LongRangeCorrections, changes_without_finalize) {
  auto config = MakeConfiguration({{"cubic_side_length", "20"},
    {"particle_type", "spce:../particle/spce_new.txt,"
                      "lj:../particle/lj_new.txt,"
                      "chain:../particle/chain10_3types.txt"},
    {"add_num_spce_particles", "3"},
    {"add_num_lj_particles", "2"},
    {"add_num_chain_particles", "1"}});
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  expect_same_lrc(config.get(), &lrc, 0);
  expect_same_selections(config.get(), &lrc);
  auto one = [&](const int part) {
    Select select;
    select.add_particle(config->select_particle(part), part);
    return select;
  };
  // sites that are not physical
  Select sites;
  sites.add_site(0, 0);
  sites.add_site(0, 2);
  config->set_selection_physical(sites, false);
  expect_same_selections(config.get(), &lrc);
  config->set_selection_physical(one(5), false);
  expect_same_selections(config.get(), &lrc);
  config->set_selection_physical(one(5), true);
  config->set_selection_physical(sites, true);
  expect_same_selections(config.get(), &lrc);
  // the type of a site
  config->set_site_type(config->particle_name_to_type("spce"), 1,
                        config->site_type_name_to_index("O"));
  expect_same_selections(config.get(), &lrc);
  lrc.check(*config);
  expect_same_lrc(config.get(), &lrc, 0);
}

// The numbers of sites are multiplied as floating point numbers, which do
// not overflow.
TEST(LongRangeCorrections, many_sites) {
  const int num = 50000;
  auto config = MakeConfiguration({{"cubic_side_length", "200"},
    {"particle_type", "lj:../particle/lj_new.txt"},
    {"add_num_lj_particles", str(num)}});
  LongRangeCorrections lrc;
  lrc.precompute(config.get(), config->get_model_params());
  ModelEmpty empty;
  empty.compute(config.get(), &lrc);
  const double expected = static_cast<double>(num)*num*
    reference_energy(*config, 0, 0);
  EXPECT_LT(expected, 0.);
  EXPECT_NEAR(expected, lrc.energy(), 1e-12*std::abs(expected));
}

}  // namespace feasst
