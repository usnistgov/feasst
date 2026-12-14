#include "utils/include/serialize.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "monte_carlo/include/trial_stage.h"
#include "monte_carlo/include/perturb_add.h"
#include "cluster/include/select_particle_avb_divalent.h"
#include "cluster/include/perturb_add_avb.h"
#include "cluster/include/compute_add_avb_divalent.h"
#include "cluster/include/trial_add_avb_divalent.h"

namespace feasst {

FEASST_MAPPER(TrialAddAVBDivalent, argtype({{"particle_type", "0"},
  {"particle_type_a", "1"}, {"particle_type_b", "1"}}));

TrialAddAVBDivalent::TrialAddAVBDivalent(argtype * args) : Trial(args) {
  class_name_ = "TrialAddAVBDivalent";
  set_description("TrialAddAVBDivalent");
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
    MakeTrialSelectParticle({{"ghost", "true"},
                             {"particle_type", particle_type}}),
    MakePerturbAdd({{"delay_add", "false"}}),
    &stage0_args);
  for (const std::string& type : {particle_type_a, particle_type_b}) {
    argtype stage1_args = stage_args;
    add_stage(
      MakeSelectParticleAVBDivalent({{"ghost", "true"},
                                     {"particle_type", type},
                                     {"neighbor_index", neighbor}}),
      MakePerturbAddAVB({{"delay_add", "false"}, {"neighbor_index", neighbor}}),
      &stage1_args);
  }
  set(MakeComputeAddAVBDivalent({{"neighbor_index", neighbor}}));
}
TrialAddAVBDivalent::TrialAddAVBDivalent(argtype args) : TrialAddAVBDivalent(&args) {
  feasst_check_all_used(args);
}

TrialAddAVBDivalent::TrialAddAVBDivalent(std::istream& istr) : Trial(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 1345, "mismatch version: " << version);
}

void TrialAddAVBDivalent::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_trial_(ostr);
  feasst_serialize_version(1345, ostr);
}

}  // namespace feasst
