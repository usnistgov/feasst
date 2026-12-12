#include "utils/test/utils.h"
#include "math/include/constants.h"
#include "math/include/utils_math.h"
#include "system/test/sys_utils.h"
#include "system/include/cells.h"
#include "system/include/visit_model_cell.h"
#include "system/include/lennard_jones.h"
#include "configuration/include/domain.h"
#include "configuration/include/select.h"

namespace feasst {

TEST(VisitModelCell, cells) {
  auto config = MakeConfiguration({{"cubic_side_length", "7"},
    {"particle_type", "spce:../particle/spce_new.txt"},
    {"add_num_spce_particles", "1"}});
  config->add(MakeGroup({{"site_type", "O"}}));

  auto visit = MakeVisitModelCell({{"min_length", "1.4"}});
  ModelParams * params = config->get_model_params();
  visit->precompute(config.get(), params);

  EXPECT_EQ(visit->cells().num_total(), 5*5*5);
//  int cell0 = round(7*7*7/2. - 0.5);
  int cell1 = round(5*5*5/2. - 0.5);
//  EXPECT_EQ(cell0, site.cell(0));
  EXPECT_EQ(cell1, config->select_site_cell(0, 0, 0));
  std::vector<int> indices = {0};
//  EXPECT_EQ(config->domain().cells(0).particles()[0].num_particles(), 0);
  EXPECT_EQ(visit->cells().particles()[0].num_particles(), 0);
//  EXPECT_EQ(config->domain().cells(0).particles()[cell0].num_particles(), 1);
  EXPECT_EQ(visit->cells().particles()[cell1].num_particles(), 1);
//  EXPECT_EQ(config->particle(0).site(0).num_cells(), 2);
  EXPECT_GE(config->select_site_cell(0, 1, 0), 0);
  Position trajectory({-3.49, -3.49, -3.49});

  DEBUG("displacing particles");
  Select select(0, config->particles());
  //select.particle(0, config);
  config->displace_particles(select, trajectory);
  visit->finalize(select, config.get());
  EXPECT_EQ(0, config->select_site_cell(0, 0, 0));
//  EXPECT_EQ(0, site.cell(1));
  DEBUG("pos " << config->site_coord(0, 2, 0));
  //EXPECT_EQ(1, config->particle(0).site(1).cell(0));
  //EXPECT_EQ(6, config->particle(0).site(2).cell(0));
  EXPECT_GE(config->select_site_cell(0, 0, 0), 0);
  EXPECT_GE(config->select_site_cell(0, 1, 0), 0);
  EXPECT_GE(config->select_site_cell(0, 2, 0), 0);
  EXPECT_EQ(visit->cells().particles()[cell1].num_particles(), 0);
//  EXPECT_EQ(config->domain().cells(1).particles()[cell1].num_particles(), 0);
  EXPECT_NE(cell1, config->select_site_cell(0, 0, 0));

  // serialize
//  Configuration config2 = test_serialize(config);
//  EXPECT_EQ(6, config2.particle(0).site(2).cell(0));
//  EXPECT_EQ(config2.domain().cells(1).particles()[cell1].num_particles(), 0);
//
//  config->remove_particle(select);
  visit->check(*config);
}

/// Use a 5 angstrom cut off
TEST(VisitModelCell, simple_lj) {
  auto config = MakeConfiguration({{"cubic_side_length", "15"},
    {"particle_type", "lj:../particle/lj.txt"},
    {"add_num_lj_particles", "2"}});
  Select select(config->newest_particle_index(), config->particles());
  config->add_particle_of_type(0);
  Select select2(config->newest_particle_index(), config->particles());
  config->remove_particle(select2);
  feasst::Position pos;
  pos.set_vector({2, 0, 0});
  config->displace_particle(select, pos);
  EXPECT_EQ(0, config->site_coord(0, 0, 0));
  EXPECT_EQ(2, config->site_coord(1, 0, 0));
  LennardJones model;
  ModelParams * params = config->get_model_params();
  model.precompute(config.get(), params);
  auto cell_visit = MakeVisitModelCell({{"min_length", "3"}});
  cell_visit->precompute(config.get(), params);
//  config->init_cells(3);
  const Cells& cells = cell_visit->cells();
  EXPECT_EQ(5*5*5, cells.num_total());
  const int center = round(5.*5.*5./2. - 0.5);
  EXPECT_EQ(config->select_site_cell(0, 0, 0), center);
  EXPECT_EQ(config->select_site_cell(1, 0, 0), center + 1);
  EXPECT_EQ(cells.particles()[center].num_sites(), 1);
  EXPECT_EQ(cells.particles()[center].particle_index(0), 0);
  EXPECT_EQ(cells.particles()[center].site_index(0, 0), 0);
  EXPECT_EQ(cells.particles()[center + 1].num_sites(), 1);
  EXPECT_EQ(cells.particles()[center + 1].particle_index(0), 1);
  EXPECT_EQ(cells.particles()[center + 1].site_index(0, 0), 0);
  config->check();
  cell_visit->check(*config);
  VisitModel visit;
  visit.precompute(config.get(), params);
  model.compute(config.get(), &visit);
  model.compute(config.get(), cell_visit.get());
  double r2 = 4;
  double pe_lj = 4*(pow(r2, -6) - pow(r2, -3));
  EXPECT_NEAR(visit.energy(), pe_lj, NEAR_ZERO);
  EXPECT_NEAR(visit.energy(), cell_visit->energy(), NEAR_ZERO);

  visit.check_energy(&model, config.get());
  cell_visit->check_energy(&model, config.get());

  DEBUG("Move to the same cell");
  pos.set_vector({-1, 1, 1});
  config->displace_particle(select, pos);
  cell_visit->finalize(select, config.get());
  EXPECT_EQ(config->select_site_cell(0, 0, 0), center);
  EXPECT_EQ(config->select_site_cell(1, 0, 0), center);
  EXPECT_EQ(cells.particles()[center].num_sites(), 2);
  EXPECT_EQ(cells.particles()[center].num_particles(), 2);
  EXPECT_EQ(cells.particles()[center].particle_index(0), 0);
  EXPECT_EQ(cells.particles()[center].particle_index(1), 1);
  EXPECT_EQ(cells.particles()[center].site_index(0, 0), 0);
  EXPECT_EQ(cells.particles()[center].site_index(1, 0), 0);
  model.compute(config.get(), &visit);
  model.compute(config.get(), cell_visit.get());
  r2 = 3;
  pe_lj = 4*(pow(r2, -6) - pow(r2, -3));
  EXPECT_NEAR(visit.energy(), pe_lj, NEAR_ZERO);
  EXPECT_NEAR(visit.energy(), cell_visit->energy(), NEAR_ZERO);

  /// test energy of selection
  model.compute(select, config.get(), &visit);
  model.compute(select, config.get(), cell_visit.get());
  EXPECT_NEAR(visit.energy(), pe_lj, NEAR_ZERO);
  EXPECT_NEAR(visit.energy(), cell_visit->energy(), 5e-15);

  visit.check_energy(&model, config.get());
  cell_visit->check_energy(&model, config.get());
}

// The cells are not updated until finalize. Thus, they cannot be used for the
// perturbed particles, even if those are all of the particles.
TEST(VisitModelCell, move_all_particles) {
  auto config = MakeConfiguration({{"cubic_side_length", "15"},
    {"particle_type", "../particle/lj.txt"}, {"add_num_0_particles", "2"}});
  config->update_positions({{0, 0, 0}, {6, 0, 0}});
  LennardJones model;
  model.precompute(config.get(), config->get_model_params());
  auto cell = MakeVisitModelCell({{"min_length", "3"}});
  cell->precompute(config.get(), config->get_model_params());
  Select select = config->selection_of_all();
  select.set_trial_state(1);
  config->update_positions({{0, 0, 0}, {1.2, 0, 0}});
  model.compute(select, config.get(), cell.get());
  EXPECT_NEAR(4.*(std::pow(1.2, -12) - std::pow(1.2, -6)), cell->energy(),
              1e-12);
}

}  // namespace feasst
