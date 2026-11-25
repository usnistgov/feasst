#include <fstream>
#include <string>
#include "utils/test/utils.h"
#include "math/include/constants.h"
#include "configuration/include/select.h"
#include "configuration/include/particle.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "system/include/lennard_jones.h"
#include "system/include/visit_model.h"
#include "system/include/visit_model_cutoff_outer.h"

namespace feasst {

TEST(VisitModelCutoffOuter, serialize) {
  auto visit = MakeVisitModelCutoffOuter();
  auto visit2 = test_serialize<VisitModelCutoffOuter, VisitModel>(*visit);
}

// Two particles of two sites, A at the origin and B at x=1.
// Return the energy of the second particle with A at x=3.5, which is beyond
// the cutoff of 3 from A of the first particle, but B of the first particle
// is within the cutoff of A of the second particle.
double dimer_energy(const std::string& cutoff_outer, VisitModel * visit) {
  const std::string file_name = "tmp/dimer_" + cutoff_outer + ".fstprt";
  std::ofstream file(file_name);
  file << "Site Types\n\n"
       << "A sigma=1 epsilon=1 cutoff=3 cutoff_outer=" << cutoff_outer << "\n"
       << "B sigma=1 epsilon=1 cutoff=3 cutoff_outer=" << cutoff_outer << "\n"
       << "\nSites\n\n0 A 0 0 0\n1 B 1 0 0\n";
  file.close();
  Configuration config({{"cubic_side_length", "20"},
                        {"particle_type", "dimer:" + file_name},
                        {"add_num_dimer_particles", "2"}});
  EXPECT_EQ(std::stod(cutoff_outer),
            config.model_params().select("cutoff_outer").value(0));
  Particle particle = config.particle(1);
  for (int site_index = 0; site_index < 2; ++site_index) {
    Site site = particle.site(site_index);
    Position position = site.position();
    position.set_coord(0, 3.5 + site_index);
    site.set_position(position);
    particle.set_site(site_index, site);
  }
  Select select;
  select.add_particle(config.select_particle(1), 1);
  config.replace_position(select, particle);
  LennardJones model;
  model.precompute(&config, config.get_model_params());
  visit->precompute(&config, config.get_model_params());
  model.compute(select, &config, visit);
  return visit->energy();
}

// The site property cutoff_outer must be read from the particle file, so
// that the particle is skipped only if its first site is beyond the cutoff
// plus twice cutoff_outer.
TEST(VisitModelCutoffOuter, skip) {
  VisitModel reference;
  const double expected = dimer_energy("1", &reference);
  // B of the first particle at 2.5 from A of the second.
  EXPECT_NEAR(4.*(std::pow(2.5, -12) - std::pow(2.5, -6)), expected,
              NEAR_ZERO);
  VisitModelCutoffOuter visit;
  EXPECT_DOUBLE_EQ(expected, dimer_energy("1", &visit));
  // A cutoff_outer that is too small skips the particle.
  VisitModelCutoffOuter visit_small;
  EXPECT_EQ(0., dimer_energy("0.01", &visit_small));
}

}  // namespace feasst
