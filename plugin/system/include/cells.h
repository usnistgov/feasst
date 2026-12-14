
#ifndef FEASST_CONFIGURATION_CELLS_H_
#define FEASST_CONFIGURATION_CELLS_H_

#include <string>
#include <vector>
#include "configuration/include/select.h"

namespace feasst {

/**
  Divide a cuboid domain into cells.
 */
class Cells {
 public:
  Cells() { set_group(); }

  // HWH: better optimize method of building list of neighboring cells.
  // HWH: currently too slow for NPT, frequent rebuilds for large systems.
  // HWH: consider elongated boxes for minimal requirement.
  /// Create the number, length and neighbors.
  /// By default, abort if there aren't more than \f$3^D\f$ cells,
  /// where D is the dimension.
  void create(const double min_length, const std::vector<double> side_lengths);

  /// Return the number.
  int num_total() const;

  /// Return the number in a dimension.
  int num(const int dimension) const { return num_[dimension]; }

  /// Return the number.
  std::vector<int> num() const { return num_; }

  /// Set the group.
  void set_group(const int index = 0) { group_ = index; }

  /// Return the group.
  int group() const { return group_; }

  /// Clear all private member data.
  void clear();

  /// Return the neighbors.
  /// The first index is the cell.
  /// The second is a list of neighboring cells (including self).
  const std::vector<std::vector<int> >& neighbor() const { return neighbor_; }

  /// Return the particles and sites within the cells.
  /// The first index is the cell index.
  const std::vector<Select>& particles() const { return particles_; }

  /// Return the number of particles within the cells.
  int num_sites() const;

  /// Return the unique number cell in which the scaled coordinate resides.
  /// Scaled coordinates are positions divided by the respective domain size.
  int id(const std::vector<double>& scaled_coord) const;

  /// Return the type.
  int type() const { return type_; }

  /// Set the type.
  void set_type(const int type) { type_ = type; }

  void add(const Select& select, const int cell) {
    particles_[cell].add(select);
    set_changed_(cell); }
  void remove(const Select& select, const int cell) {
    particles_[cell].remove(select);
    set_changed_(cell); }
  void update(const Select& select, const int cell_new, const int cell_old);

  // Return the sites in the cell as a list of indices in SiteArrays, in the same
  // order as particles(), given SiteArrays::first_site.
  // The list is only made again after the cell changes.
  const std::vector<int>& site_list(const int cell,
                                    const std::vector<int>& first_site);

  std::string str() const;

  void serialize(std::ostream& ostr) const;
  explicit Cells(std::istream& istr);
  virtual ~Cells() {}

 private:
  int group_;
  int type_ = -1;

  // per dimension vectors
  std::vector<int> num_;

  // per cell vectors
  std::vector<std::vector<int> > neighbor_;
  std::vector<Select> particles_;  // particles for each cell

  // temporary and not serialized
  std::vector<std::vector<int> > site_lists_;
  std::vector<char> is_listed_;
  void set_changed_(const int cell) {
    if (cell < static_cast<int>(is_listed_.size())) is_listed_[cell] = 0; }

  /// Return the unique cell id number for a given cell vector.
  int id_(std::vector<int> position);

  /// Build neighbors. HWH optimize this
  void build_neighbors_2D_();
  void build_neighbors_3D_();

  /// Build neighbors for the dimension of num_.
  void build_neighbors_();

  /// Build list of particles in cells.
  void build_particles_();
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_CELLS_H_
