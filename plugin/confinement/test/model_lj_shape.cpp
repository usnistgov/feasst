#include "utils/test/utils.h"
#include "monte_carlo/test/monte_carlo_utils.h"
#include "shape/include/half_space.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "confinement/include/model_lj_shape.h"

namespace feasst {

TEST(ModelLJShape, half_space) {
  HalfSpace half_space({
    {"dimension", "2"},
    {"intersection", "1."},
    {"direction", "1"},
  });
  ModelLJShape model(std::make_shared<HalfSpace>(half_space));
  auto config = MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "atom:../particle/atom_new.txt"},
    {"add_num_atom_particles", "1"}});
  ModelParams model_params = config->model_params();
  model.precompute(config.get(), &model_params);
  std::shared_ptr<Model> model2 = test_serialize<ModelLJShape, Model>(model);

  const int site_type = config->site_type(0, 0);
  Position site_pos;
  config->site_position(0, 0, &site_pos);
  EXPECT_LT(1e100, model.energy(site_pos, site_type, *config, model_params));
  Position pos;
  pos.set_vector({-24.23, 35.45, 1.5000001});
  config->displace_particles(config->selection_of_all(), pos);
  double u_theory = std::pow(1./0.5000001, 3) - std::pow(1./3., 3);
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(u_theory, model.energy(site_pos, site_type, *config, model_params), 2e-14);
  pos.set_vector({0, 0, 2.5});
  config->displace_particle(config->selection_of_all(), pos);
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(0, model.energy(site_pos, site_type, *config, model_params), 1e-15);
  pos.set_vector({0, 0, -0.00001});
  config->displace_particle(config->selection_of_all(), pos);
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(3.66669086690474E-07, model.energy(site_pos, site_type, *config, model_params), 1e-15);

  // Without shift
  ModelLJShape model3(std::make_shared<HalfSpace>(half_space), {{"disable_shift", "true"}});
  model3.precompute(config.get(), &model_params);
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(0.037037403706123712, model3.energy(site_pos, site_type, *config, model_params), 1e-15);

  pos.set_vector({0, 0, -3.});
  config->displace_particle(config->selection_of_all(), pos);
  config->site_position(0, 0, &site_pos);
  EXPECT_LT(1e100, model.energy(site_pos, site_type, *config, model_params));
}

TEST(ModelLJShape, wall_sigma) {
  HalfSpace half_space({
    {"dimension", "2"},
    {"intersection", "1."},
    {"direction", "1"},
  });
  ModelLJShape model(std::make_shared<HalfSpace>(half_space),
    {{"wall_sigma", "5"}, {"wall_epsilon", "6"}});
  auto config = MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "atom:../particle/atom_new.txt"},
    {"add_num_atom_particles", "1"}});
  ModelParams model_params = config->model_params();
  model.precompute(config.get(), &model_params);
  std::shared_ptr<Model> model2 = test_serialize<ModelLJShape, Model>(model);

  const int site_type = config->site_type(0, 0);
  Position site_pos;
  Position pos;
  pos.set_vector({-24.23, 35.45, 1.5000001});
  config->displace_particles(config->selection_of_all(), pos);
  double u_theory = std::sqrt(6)*(std::pow(3./0.5000001, 3) - std::pow(3./3., 3));
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(u_theory, model.energy(site_pos, site_type, *config, model_params), 2e-12);
}

TEST(ModelLJShape, mie) {
  HalfSpace half_space({
    {"dimension", "2"},
    {"intersection", "1."},
    {"direction", "1"},
  });
  ModelLJShape model(std::make_shared<HalfSpace>(half_space),
    {{"alpha", "mie_lambda_a"}});
  auto config = MakeConfiguration({{"cubic_side_length", "8"},
    {"particle_type", "atom:../particle/mie.txt"},
    {"add_num_atom_particles", "1"}});
  ModelParams model_params = config->model_params();
  model.precompute(config.get(), &model_params);
  std::shared_ptr<Model> model2 = test_serialize<ModelLJShape, Model>(model);

  const int site_type = config->site_type(0, 0);
  Position site_pos;
  Position pos;
  pos.set_vector({-24.23, 35.45, 1.5000001});
  config->displace_particles(config->selection_of_all(), pos);
  double u_theory = std::sqrt(1)*(std::pow(1./0.5000001, 8) - std::pow(1./3., 8));
  config->site_position(0, 0, &site_pos);
  EXPECT_NEAR(u_theory, model.energy(site_pos, site_type, *config, model_params), 2e-12);
}

}  // namespace feasst
