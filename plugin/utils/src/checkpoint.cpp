#include <cstdio>  // rename, remove
#include "utils/include/checkpoint.h"
#include "utils/include/arguments.h"
#include "utils/include/io.h"
#include "utils/include/serialize.h"

namespace feasst {

Checkpoint::Checkpoint(argtype args) {
  rename_deprecated("Checkpoint", "num_hours", "hours_per", &args);
  rename_deprecated("Checkpoint", "num_hours_terminate", "max_hours", &args);
  num_hours_ = dble("hours_per", &args, 1.);
  num_hours_terminate_ = dble("max_hours", &args, -1);
  checkpoint_file_ = str("checkpoint_file", &args, "");
  if (used("file_name", args)) {
    WARN("Checkpoint::file_name renamed to checkpoint_file.");
    checkpoint_file_ = str("file_name", &args);
  }
  writes_per_backup_ = integer("writes_per_backup", &args, 0);
  if (writes_per_backup_ < 0) {
    WARN("Checkpoint::writes_per_backup=" << writes_per_backup_ << " (a "
      << "backup with .bak appended) is deprecated, and is now 0 (no backup), "
      << "because the previous checkpoint is replaced only after the new one "
      << "is written completely.");
    writes_per_backup_ = 0;
  }
  first_hours_ = cpu_hours();
  feasst_check_all_used(args);
}

bool Checkpoint::write_(const std::string& contents,
    const std::string& append_backup) const {
  const std::string tmp_file = checkpoint_file_ + ".tmp";
  std::ofstream file(tmp_file, std::ofstream::out | std::ofstream::trunc);
  file << contents;
  // closing also writes any remaining buffer.
  file.close();
  if (!file.good()) {
    WARN("Failed to write checkpoint to " << tmp_file << ". Check that the "
      << "disk is not full. Any previous checkpoint was not changed.");
    std::remove(tmp_file.c_str());
    return false;
  }
  if (!append_backup.empty()) file_backup(checkpoint_file_, append_backup);
  if (std::rename(tmp_file.c_str(), checkpoint_file_.c_str()) != 0) {
    WARN("Failed to rename checkpoint " << tmp_file << " to "
      << checkpoint_file_);
    return false;
  }
  return true;
}

void Checkpoint::serialize(std::ostream& ostr) const {
  feasst_serialize_version(224, ostr);
  feasst_serialize(checkpoint_file_, ostr);
  feasst_serialize(num_hours_, ostr);
  feasst_serialize(num_hours_terminate_, ostr);
  feasst_serialize(writes_per_backup_, ostr);
  feasst_serialize(previous_backup_, ostr);
  feasst_serialize(writes_since_backup_, ostr);
}

Checkpoint::Checkpoint(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 223 && version <= 224, "version mismatch: " << version);
  feasst_deserialize(&checkpoint_file_, istr);
  feasst_deserialize(&num_hours_, istr);
  feasst_deserialize(&num_hours_terminate_, istr);
  feasst_deserialize(&writes_per_backup_, istr);
  if (writes_per_backup_ < 0) writes_per_backup_ = 0;
  feasst_deserialize(&previous_backup_, istr);
  if (version >= 224) {
    feasst_deserialize(&writes_since_backup_, istr);
  }
  first_hours_ = cpu_hours();
}

}  // namespace feasst
