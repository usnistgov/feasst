#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "system/include/synchronize_data.h"

namespace feasst {

void SynchronizeData::clear() {
  dble_1D_.clear();
  int_1D_.clear();
  int_2D_.clear();
  int64_1D_.clear();
  dble_2D_.clear();
  dble_3D_.clear();
  dble_4D_.clear();
}

void SynchronizeData::serialize(std::ostream& ostr) const {
  feasst_serialize_version(2465, ostr);
  feasst_serialize(dble_1D_, ostr);
  feasst_serialize(int_1D_, ostr);
  feasst_serialize(int_2D_, ostr);
  feasst_serialize(int64_1D_, ostr);
  feasst_serialize(dble_2D_, ostr);
  feasst_serialize(dble_3D_, ostr);
  feasst_serialize(dble_4D_, ostr);
}

SynchronizeData::SynchronizeData(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 2462 && version <= 2465, "mismatch version: " << version);
  feasst_deserialize(&dble_1D_, istr);
  feasst_deserialize(&int_1D_, istr);
  if (version >= 2463) {
    feasst_deserialize(&int_2D_, istr);
  }
  feasst_deserialize(&int64_1D_, istr);
  feasst_deserialize(&dble_2D_, istr);
  feasst_deserialize(&dble_3D_, istr);
  if (version >= 2464) {
    feasst_deserialize(&dble_4D_, istr);
  }
  if (version < 2465) {
    // Removed 5D and 6D data and neighbor lists, only used by EnergyMap.
    for (int data = 0; data < 4; ++data) {
      int size;
      feasst_deserialize(&size, istr);
      ASSERT(size == 0, "Checkpoints with an EnergyMap from a previous version "
        << "of FEASST are not supported.");
    }
  }
}

SynchronizeData::SynchronizeData(const SynchronizeData&) = default;
SynchronizeData::SynchronizeData(SynchronizeData&&) noexcept = default;
SynchronizeData& SynchronizeData::operator=(const SynchronizeData&) = default;
SynchronizeData& SynchronizeData::operator=(SynchronizeData&&) noexcept = default;
SynchronizeData::~SynchronizeData() {}

}  // namespace feasst
