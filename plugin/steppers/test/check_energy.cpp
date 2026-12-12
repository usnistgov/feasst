#include <memory>
#include <sstream>
#include <string>
#include "utils/test/utils.h"
#include "configuration/include/configuration.h"
#include "system/include/energy_map.h"
#include "system/include/lennard_jones.h"
#include "system/include/potential.h"
#include "system/include/system.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_inner.h"
#include "monte_carlo/include/criteria.h"
#include "monte_carlo/include/monte_carlo.h"
#include "steppers/include/check_energy.h"

namespace feasst {

std::shared_ptr<MonteCarlo> lj_gas(const argtype& potential) {
  return MakeMonteCarlo({{
    {"RandomMT19937", {{"seed", "123"}}},
    {"Configuration", {{"cubic_side_length", "8"},
      {"particle_type", "lj:../particle/lj_new.txt"}}},
    {"Potential", potential},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "10"}}},
    {"Metropolis", {{}}},
    {"TrialTranslate", {{"tunable_param", "1"}}},
    {"TrialAdd", {{"particle_type", "lj"}}},
    {"Run", {{"until_num_particles", "20"}}},
  }}, true);
}

TEST(CheckEnergy, unoptimized) {
  for (const std::string visit : {"VisitModel", "VisitModelCutoffOuter"}) {
    for (const argtype& args : {argtype({{"tolerance", "1e-9"}}),
                                argtype({{"decimal_places", "8"}})}) {
      auto mc = lj_gas({{"Model", "LennardJones"}, {"VisitModel", visit}});
      mc->add(MakeCheckEnergy(args));
      mc->attempt(50);
    }
  }
}

// Scale the energy of the entire configuration, but not of the unoptimized loop.
class VisitModelWrong : public VisitModel {
 public:
  using VisitModel::compute;
  void compute(ModelTwoBody * model, const ModelParams& model_params,
      Configuration * config, const int group_index) override {
    VisitModel::compute(model, model_params, config, group_index);
    set_energy(1.001*energy());
  }
};

// The running energy has the same error, so only the new check finds it.
TEST(CheckEnergy, wrong_optimization) {
  auto mc = lj_gas({{"Model", "LennardJones"}});
  System * system = mc->get_system();
  system->set_unoptimized(0, MakePotential(MakeLennardJones(),
    std::make_shared<VisitModelWrong>()));
  mc->initialize_criteria();
  EXPECT_NE(0., mc->criteria().current_energy());
  TRY(
    CheckEnergy(argtype({{"decimal_places", "8"}})).update(mc.get());
    CATCH_PHRASE("Unoptimized energy check failure");
  );
}

// The EnergyMap is the same object with the same contents after the check.
TEST(CheckEnergy, unoptimized_energy_map) {
  auto mc = lj_gas({{"Model", "LennardJones"}, {"EnergyMap", "EnergyMapNeighbor"}});
  System * system = mc->get_system();
  system->unoptimized_energy(0);
  const VisitModelInner& inner = system->potential(0).visit_model().inner();
  const EnergyMap * map = &inner.energy_map();
  std::stringstream before, after;
  map->serialize(before);
  system->get_potential(0)->check_unoptimized(system->get_configuration(),
                                              1e-9, -1);
  EXPECT_EQ(map, &inner.energy_map());
  map->serialize(after);
  EXPECT_EQ(before.str(), after.str());
  mc->add(MakeCheckEnergy({{"tolerance", "1e-9"}}));
  mc->attempt(20);
}

}  // namespace feasst
