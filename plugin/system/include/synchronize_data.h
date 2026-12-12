
#ifndef FEASST_SYSTEM_SYNCHRONIZE_DATA_H_
#define FEASST_SYSTEM_SYNCHRONIZE_DATA_H_

#include <cstdint>
#include <vector>
#include <ostream>

namespace feasst {

typedef std::vector<std::vector<std::vector<std::vector<double> > > > vec4;

/**
  This is a generic data container used to synchronized derived classes from
  base classes.
 */
class SynchronizeData {
 public:
  SynchronizeData() {}
  SynchronizeData(const SynchronizeData&);
  SynchronizeData(SynchronizeData&&) noexcept;
  SynchronizeData& operator=(const SynchronizeData&);
  SynchronizeData& operator=(SynchronizeData&&) noexcept;
  ~SynchronizeData();

  /// Return 1D double precision data.
  const std::vector<double>& dble_1D() const { return dble_1D_; }

  /// Return 1D 32-bit integer data.
  const std::vector<int>& int_1D() const { return int_1D_; }

  /// Return 1D 64-bit integer data.
  const std::vector<int64_t>& int64_1D() const { return int64_1D_; }

  /// Get 1D double precision data.
  std::vector<double> * get_dble_1D() { return &dble_1D_; }

  /// Get 1D 32-bit integer data.
  std::vector<int> * get_int_1D() { return &int_1D_; }

  /// Return 2D 32-bit integer data.
  const std::vector<std::vector<int> >& int_2D() const { return int_2D_; }

  /// Get 1D 32-bit integer data.
  std::vector<std::vector<int> > * get_int_2D() { return &int_2D_; }

  /// Get 1D 64-bit integer data.
  std::vector<int64_t> * get_int64_1D() { return &int64_1D_; }

  /// Return 2D data.
  const std::vector<std::vector<double> >& dble_2D() const { return dble_2D_; }

  /// Get 2D data.
  std::vector<std::vector<double> > * get_dble_2D() { return &dble_2D_; }

  /// Return 3D data.
  const std::vector<std::vector<std::vector<double> > >& dble_3D() const {
    return dble_3D_; }

  /// Get 3D data.
  std::vector<std::vector<std::vector<double> > > * get_dble_3D() {
    return &dble_3D_; }

  /// Return 4D data.
  const vec4& dble_4D() const { return dble_4D_; }

  /// Get 4D data.
  vec4 * get_dble_4D() { return &dble_4D_; }

  /// Clear all data
  void clear();

  void serialize(std::ostream& ostr) const;
  explicit SynchronizeData(std::istream& istr);

 private:
  std::vector<double> dble_1D_;
  std::vector<int> int_1D_;
  std::vector<int64_t> int64_1D_;
  std::vector<std::vector<int> > int_2D_;
  std::vector<std::vector<double> > dble_2D_;
  std::vector<std::vector<std::vector<double> > > dble_3D_;
  vec4 dble_4D_;
};

}  // namespace feasst

#endif  // FEASST_SYSTEM_SYNCHRONIZE_DATA_H_
