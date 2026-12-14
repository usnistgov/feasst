#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/perturb_remove.h"
#include "cluster/include/select_particle_avb_divalent.h"
#include "cluster/include/compute_remove_avb_divalent.h"
#include "cluster/include/trial_remove_avb_divalent.h"

namespace feasst {

FEASST_MAPPER(TrialRemoveAVBDivalent, argtype({{"particle_type", "0"},
  {"particle_type_a", "1"}, {"particle_type_b", "1"}}));

TrialRemoveAVBDivalent::TrialRemoveAVBDivalent(argtype * args) : Trial(args) {
  class_name_ = "TrialRemoveAVBDivalent";
  set_description("TrialRemoveAVBDivalent");
  const std::string particle_type = str("particle_type", args);
  const std::string particle_type_a = str("particle_type_a", args);
  const std::string particle_type_b = str("particle_type_b", args);
  for (const std::string key : {"site_index_a", "site_index_b"}) {
    if (used(key, *args)) {
      WARN("Deprecated Trial[Add,Remove,Transfer]AVBDivalent::" << key << ", " <<
        "which has no effect because each particle must have only one site.");
      str(key, args);
    }
  }
  const std::string neighbor = str("neighbor_index", args, "0");
  ASSERT(particle_type_a == particle_type_b,
    "hard coded for type_a == type_b in Compute");
  ASSERT(particle_type != particle_type_b,
    "hard coded for type( " << particle_type << ") != type_a(" <<
    particle_type_b << ") in Compute");

  // Each stage has the same arguments (e.g., ref).
  const argtype stage_args = get_stage_args(args);
  argtype stage0_args = stage_args;
  add_stage(
    MakeTrialSelectParticle({{"ghost", "false"},
                             {"particle_type", particle_type}}),
    MakePerturbRemove(),
    &stage0_args);
  for (const std::string& type : {particle_type_a, particle_type_b}) {
    argtype stage1_args = stage_args;
    add_stage(
      MakeSelectParticleAVBDivalent({{"ghost", "false"},
                                     {"particle_type", type},
                                     {"neighbor_index", neighbor}}),
      MakePerturbRemove(),
      &stage1_args);
  }
  set(MakeComputeRemoveAVBDivalent({{"neighbor_index", neighbor}}));
}
TrialRemoveAVBDivalent::TrialRemoveAVBDivalent(argtype args) : TrialRemoveAVBDivalent(&args) {
  feasst_check_all_used(args);
}

TrialRemoveAVBDivalent::TrialRemoveAVBDivalent(std::istream& istr) : Trial(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 9678, "mismatch version: " << version);
}

void TrialRemoveAVBDivalent::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_trial_(ostr);
  feasst_serialize_version(9678, ostr);
}

}  // namespace feasst
