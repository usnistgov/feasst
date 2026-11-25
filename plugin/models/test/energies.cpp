#include <cmath>
#include <vector>
#include <algorithm>
#include <memory>
#include <string>
#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "system/include/lennard_jones.h"
#include "system/include/model_two_body_factory.h"
#include "models/include/lennard_jones_alpha.h"
#include "models/include/lennard_jones_cut_shift.h"
#include "models/include/lennard_jones_force_shift.h"

namespace feasst {

// Compare ModelTwoBody::energies with Model::energy for each pair.
void compare_energies(std::shared_ptr<ModelTwoBody> model,
                      const std::string particle) {
  auto config = MakeConfiguration({{"particle_type", particle}});
  model->precompute(config.get(), config->get_model_params());
  const ModelParams& params = config->model_params();
  // includes zero, the hard sphere, the cutoff of 3 and beyond.
  const std::vector<double> r2 = {0., 1e-4, 0.03, 0.04, 0.0400001, 0.09, 0.5,
    0.9, 1., 1.2, 1.259921, 2.25, 6.25, 8.99, 9., 9.01, 16., 1e-300, 1e300};
  std::vector<double> en(r2.size(), -1.);
  model->energies(r2.data(), static_cast<int>(r2.size()), 0, 0, params,
                  en.data());
  int num_finite = 0;
  for (int i = 0; i < static_cast<int>(r2.size()); ++i) {
    const double expected = model->energy(r2[i], 0, 0, params);
    EXPECT_NEAR(expected, en[i], 1e-14*std::max(1., std::abs(expected)))
      << model->class_name() << " r2 " << r2[i];
    if (std::abs(expected) > 1e-6 && std::abs(expected) < 1e100) {
      ++num_finite;
    }
  }
  EXPECT_GT(num_finite, 8);
}

TEST(ModelTwoBody, energies) {
  compare_energies(MakeLennardJones(), "../particle/lj_new.txt");
  compare_energies(MakeLennardJones({{"hard_sphere_threshold", "0.3"}}),
                   "../particle/lj_new.txt");
  compare_energies(std::make_shared<LennardJonesAlpha>(),
                   "../particle/lj_new.txt");
  compare_energies(std::make_shared<LennardJonesCutShift>(),
                   "../particle/lj_new.txt");
  compare_energies(std::make_shared<LennardJonesForceShift>(),
                   "../particle/lj_new.txt");
}

// These are not optimized and must give the energy of the derived class.
TEST(ModelTwoBody, energies_not_optimized) {
  compare_energies(
    std::make_shared<LennardJonesAlpha>(argtype({{"alpha", "12"}})),
    "../particle/lj_new.txt");
  compare_energies(MakeLennardJonesForceShift({{"alpha", "12"}}),
                   "../particle/lj_new.txt");
  compare_energies(std::make_shared<LennardJonesForceShift>(),
                   "../plugin/models/particle/ljdelta.txt");
  compare_energies(std::make_shared<LennardJonesForceShift>(),
                   "../plugin/models/particle/ljlambda.txt");
  compare_energies(std::make_shared<LennardJonesCutShift>(),
                   "../plugin/models/particle/ljlambda.txt");
  auto factory = MakeModelTwoBodyFactory();
  factory->add(MakeLennardJones());
  compare_energies(factory, "../particle/lj_new.txt");
}

}  // namespace feasst
