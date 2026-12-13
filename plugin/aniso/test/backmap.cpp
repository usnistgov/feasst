#include "utils/test/utils.h"
#include "configuration/include/domain.h"
#include "monte_carlo/include/monte_carlo.h"
#include "aniso/include/tabulate_two_rigid_body_3D.h"
#include "aniso/include/backmap.h"

namespace feasst {

TEST(MonteCarlo, backmap_LONG) {
  WARN("update for more simple backmap with 2d L");
  auto mc = MakeMonteCarlo({{
    {"Configuration", {
      {"particle_type", "../plugin/steppers/test/data/mab.txt"},
      {"xyz_euler_file", "../plugin/steppers/test/data/nvt0.xyze"},
    }},
    {"Potential", {{"VisitModel", "DontVisitModel"}}},
    {"ThermoParams", {{"beta", "1"}, {"chemical_potential", "1"}}},
    {"Metropolis", {{}}},
    //{"Metropolis", {{"trials_per_cycle", "10"}, {"cycles_to_complete", "10"}}},
    {"ReadConfigFromFile", {{"input_file", "../plugin/steppers/test/data/nvt0.xyze"}}},
    {"Backmap", {{"trials_per_write", "1"}, {"output_file", "tmp/backmap.xyz"}, {"sites", "0,3"}, {"fstprts", "../plugin/aniso/test/data/fc.txt,../plugin/aniso/test/data/fc.txt"}}},
    {"Run", {{"until", "complete"}}},
  }}, true);
}

}  // namespace feasst
