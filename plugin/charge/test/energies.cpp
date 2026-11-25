#include <cmath>
#include <vector>
#include <algorithm>
#include <memory>
#include <string>
#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "configuration/include/model_params.h"
#include "system/include/lennard_jones.h"
#include "system/include/model_two_body_factory.h"
#include "models/include/lennard_jones_force_shift.h"
#include "charge/include/charge_screened.h"
#include "system/include/hard_sphere.h"
#include "models/include/lennard_jones_alpha.h"
#include "models/include/lennard_jones_cut_shift.h"

namespace feasst {

// Compare ModelTwoBody::energies with Model::energy for each pair of SPC/E
// site types, from zero distance to the cutoff of 10.
void compare_charge_energies(std::shared_ptr<ModelTwoBody> model) {
  auto config = MakeConfiguration({{"cubic_side_length", "30"},
    {"particle_type", "spce:../particle/spce_new.txt"}});
  config->add_model_param("alpha", 5.6/30.);
  model->precompute(config.get(), config->get_model_params());
  const ModelParams& params = config->model_params();
  // includes the squares of the hard sphere thresholds, computed as in
  // ChargeScreened.
  const std::vector<double> r2 = {0., 1e-4, 0.0399, 0.04, 0.2*0.2, 0.0401,
    0.5*0.5, 0.5, 0.9, 1., 2.25, 6.25, 9., 12.3, 30., 64., 99.9, 100.};
  int num_finite = 0;
  for (int type1 = 0; type1 < config->num_site_types(); ++type1) {
    for (int type2 = 0; type2 < config->num_site_types(); ++type2) {
      std::vector<double> en(r2.size(), -1.);
      model->energies(r2.data(), static_cast<int>(r2.size()), type1, type2,
                      params, en.data());
      for (int i = 0; i < static_cast<int>(r2.size()); ++i) {
        const double expected = model->energy(r2[i], type1, type2, params);
        EXPECT_NEAR(expected, en[i], 1e-14*std::max(1., std::abs(expected)))
          << model->class_name() << " " << type1 << " " << type2
          << " r2 " << r2[i];
        if (std::abs(expected) > 1e-6 && std::abs(expected) < 1e100) {
          ++num_finite;
        }
      }
    }
  }
  EXPECT_GT(num_finite, 30);
}

TEST(ChargeScreened, energies) {
  compare_charge_energies(MakeChargeScreened({{"erfc_table_size", "0"}}));
  compare_charge_energies(MakeChargeScreened({{"erfc_table_size", "2e4"}}));
  compare_charge_energies(MakeChargeScreened({{"erfc_table_size", "2e4"},
    {"hard_sphere_threshold", "0.5"}}));
  compare_charge_energies(MakeChargeScreened({{"erfc_table_size", "0"},
    {"hard_sphere_threshold", "0.5"}}));
}

// The arrays of squared distances and energies must not overlap.
TEST(ModelTwoBody, energies_overlap) {
  auto config = MakeConfiguration({{"cubic_side_length", "30"},
    {"particle_type", "spce:../particle/spce_new.txt"}});
  config->add_model_param("alpha", 5.6/30.);
  std::vector<std::shared_ptr<ModelTwoBody> > models = {
    MakeLennardJones(), MakeChargeScreened(),
    MakeModelTwoBodyFactory(MakeLennardJones(), MakeChargeScreened())};
  for (std::shared_ptr<ModelTwoBody> model : models) {
    model->precompute(config.get(), config->get_model_params());
    std::vector<double> values = {1., 2., 3., 4., 5.};
    std::vector<double> energies(5);
    model->energies(values.data(), 5, 0, 0, config->model_params(),
                    energies.data());
    model->energies(values.data(), 2, 0, 0, config->model_params(),
                    values.data() + 2);
    TRY(
      model->energies(values.data(), 3, 0, 0, config->model_params(),
                      values.data() + 2);
      CATCH_PHRASE("must not overlap");
    );
    TRY(
      model->energies(values.data(), 3, 0, 0, config->model_params(),
                      values.data());
      CATCH_PHRASE("must not overlap");
    );
  }
}

TEST(ModelTwoBodyFactory, energies) {
  for (const std::string table : {"0", "2e4"}) {
    auto factory = MakeModelTwoBodyFactory();
    factory->add(MakeLennardJones());
    factory->add(MakeChargeScreened({{"erfc_table_size", table}}));
    compare_charge_energies(factory);
    auto factory2 = MakeModelTwoBodyFactory();
    factory2->add(MakeLennardJonesForceShift());
    factory2->add(MakeChargeScreened({{"erfc_table_size", table}}));
    compare_charge_energies(factory2);
  }
}

// Compare PairTerms::energy with Model::energy for each pair of SPC/E site
// types, from zero distance to the cutoff of 10.
void compare_pair_terms(std::shared_ptr<ModelTwoBody> model,
                        const bool lj, const bool coulomb,
                        const bool exact = false,
                        const double cutoff = -1.) {
  auto config = MakeConfiguration({{"cubic_side_length", "30"},
    {"particle_type", "spce:../particle/spce_new.txt"}});
  config->add_model_param("alpha", 5.6/30.);
  if (cutoff > 0.) {
    for (int type = 0; type < config->num_site_types(); ++type) {
      config->set_model_param("cutoff", type, cutoff);
    }
  }
  model->precompute(config.get(), config->get_model_params());
  const ModelParams& params = config->model_params();
  const std::vector<double> r2 = {0., 1e-4, 0.0399, 0.04, 0.2*0.2, 0.0401,
    0.5*0.5, 0.5, 0.9, 1., 2.25, 6.25, 9., 12.3, 30., 64., 99.9, 100.};
  int num_finite = 0;
  for (int type1 = 0; type1 < config->num_site_types(); ++type1) {
    for (int type2 = 0; type2 < config->num_site_types(); ++type2) {
      PairTerms terms;
      ASSERT(model->pair_terms(type1, type2, params, &terms),
        model->class_name());
      EXPECT_EQ(lj, terms.lj);
      EXPECT_EQ(coulomb, terms.coulomb);
      for (const double rsq : r2) {
        const double expected = model->energy(rsq, type1, type2, params);
        if (exact) {
          EXPECT_EQ(expected, terms.energy(rsq)) << model->class_name();
        } else {
          EXPECT_NEAR(expected, terms.energy(rsq),
                      1e-14*std::max(1., std::abs(expected)))
            << model->class_name() << " " << type1 << " " << type2
            << " r2 " << rsq;
        }
        if (std::abs(expected) > 1e-6 && std::abs(expected) < 1e100) {
          ++num_finite;
        }
      }
    }
  }
  if (cutoff < 0.) {
    EXPECT_GT(num_finite, 8);
  }
}

TEST(ModelTwoBody, pair_terms) {
  compare_pair_terms(MakeLennardJones(), true, false, true);
  compare_pair_terms(MakeLennardJones({{"hard_sphere_threshold", "0.3"}}),
                     true, false, true);
  compare_pair_terms(std::make_shared<LennardJonesAlpha>(), true, false);
  compare_pair_terms(std::make_shared<LennardJonesCutShift>(), true, false);
  compare_pair_terms(MakeLennardJonesForceShift(), true, false);
  for (const std::string table : {"0", "2e4"}) {
    compare_pair_terms(MakeChargeScreened({{"erfc_table_size", table}}),
                       false, true, true);
    compare_pair_terms(MakeModelTwoBodyFactory(MakeLennardJones(),
      MakeChargeScreened({{"erfc_table_size", table}})), true, true, true);
    compare_pair_terms(MakeModelTwoBodyFactory(
      MakeChargeScreened({{"erfc_table_size", table}}),
      MakeLennardJonesForceShift()), true, true);
    compare_pair_terms(MakeModelTwoBodyFactory(MakeLennardJonesCutShift(),
      MakeChargeScreened({{"erfc_table_size", table}})), true, true);
  }
  // A cutoff within the hard sphere of oxygen (0.2*3.166), so that the shift
  // of the energy is NEAR_INFINITY, and is subtracted from NEAR_INFINITY.
  compare_pair_terms(std::make_shared<LennardJonesCutShift>(), true, false,
                     true, 0.5);
  compare_pair_terms(MakeLennardJonesForceShift(), true, false, false, 0.5);
}

// Models that are not given by PairTerms.
TEST(ModelTwoBody, pair_terms_not_supported) {
  auto config = MakeConfiguration({{"cubic_side_length", "30"},
    {"particle_type", "spce:../particle/spce_new.txt"}});
  config->add_model_param("alpha", 5.6/30.);
  const ModelParams& params = config->model_params();
  PairTerms terms;
  std::vector<std::shared_ptr<ModelTwoBody> > models = {
    MakeHardSphere(),
    std::make_shared<LennardJonesAlpha>(argtype({{"alpha", "12"}})),
    MakeLennardJonesForceShift({{"alpha", "12"}}),
    MakeModelTwoBodyFactory(MakeLennardJones(), MakeHardSphere()),
    MakeModelTwoBodyFactory(MakeLennardJones(), MakeLennardJones())};
  for (auto model : models) {
    model->precompute(config.get(), config->get_model_params());
    EXPECT_FALSE(model->pair_terms(0, 0, params, &terms))
      << model->class_name();
  }
  auto delta = MakeConfiguration({{"particle_type",
    "../plugin/models/particle/ljdelta.txt"}});
  auto model = MakeLennardJonesForceShift();
  model->precompute(delta.get(), delta->get_model_params());
  EXPECT_FALSE(model->pair_terms(0, 0, delta->model_params(), &terms));
}

}  // namespace feasst
