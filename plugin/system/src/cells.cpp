#include <cmath>
#include "math/include/utils_math.h"
#include "utils/include/debug.h"
#include "utils/include/serialize.h"
#include "system/include/cells.h"

namespace feasst {

void Cells::create(const double min_length,
                   const std::vector<double> side_lengths) {
  ASSERT(min_length > 1e-15, "min_length(" << min_length << ") too small");
  clear();
  for (double side_length : side_lengths) {
    const int num = static_cast<int>(side_length/min_length);
    ASSERT(num >= 0, "num: "  << num);
    num_.push_back(num);
  }
  if (num_total() <= std::pow(3, side_lengths.size())) {
    clear();
    return;
  }
  ASSERT(num_total() < 1e8, "too many cells");
  build_neighbors_();
  build_particles_();
}

void Cells::build_neighbors_3D_() {
  for (int xcell1 = 0; xcell1 < num(0); ++xcell1) {
  for (int ycell1 = 0; ycell1 < num(1); ++ycell1) {
  for (int zcell1 = 0; zcell1 < num(2); ++zcell1) {
    const int cell = id_({xcell1, ycell1, zcell1});
    assert_in_bounds(cell, neighbor_);
    for (int xcell2 = xcell1 - 1; xcell2 <= xcell1 + 1; ++xcell2) {
    for (int ycell2 = ycell1 - 1; ycell2 <= ycell1 + 1; ++ycell2) {
    for (int zcell2 = zcell1 - 1; zcell2 <= zcell1 + 1; ++zcell2) {
      neighbor_[cell].push_back(id_({xcell2, ycell2, zcell2}));
    }}}
  }}}
}

void Cells::build_neighbors_2D_() {
  for (int xcell1 = 0; xcell1 < num(0); ++xcell1) {
  for (int ycell1 = 0; ycell1 < num(1); ++ycell1) {
    const int cell = id_({xcell1, ycell1});
    for (int xcell2 = xcell1 - 1; xcell2 <= xcell1 + 1; ++xcell2) {
    for (int ycell2 = ycell1 - 1; ycell2 <= ycell1 + 1; ++ycell2) {
      neighbor_[cell].push_back(id_({xcell2, ycell2}));
    }}
  }}
}

void Cells::build_particles_() {
  particles_.resize(num_total());
  is_listed_.clear();
}

int Cells::num_total() const {
  return product(num_);
}

void Cells::clear() {
  num_.clear();
  neighbor_.clear();
  is_listed_.clear();
}

const std::vector<int>& Cells::site_list(const int cell,
    const std::vector<int>& first_site) {
  if (is_listed_.size() != particles_.size()) {
    is_listed_.assign(particles_.size(), 0);
    site_lists_.resize(particles_.size());
  }
  std::vector<int>& list = site_lists_[cell];
  if (!is_listed_[cell]) {
    list.clear();
    const Select& select = particles_[cell];
    for (int index = 0; index < select.num_particles(); ++index) {
      const int first = first_site[select.particle_index(index)];
      for (const int site_index : select.site_indices(index)) {
        list.push_back(first + site_index);
      }
    }
    is_listed_[cell] = 1;
  }
  return list;
}

int Cells::id_(std::vector<int> position) {
  const int mx = num_[0];
  if (static_cast<int>(position.size()) == 2) {
    const int my = num_[1];
    return (position[0] + mx)%mx +
           mx*((position[1] + my)%my);
  } else if (static_cast<int>(position.size()) == 3) {
    const int my = num_[1];
    const int mz = num_[2];
    return (position[0] + mx )%mx +
           mx*((position[1] + my)%my +
           my*((position[2] + mz)%mz));
  }
  ASSERT(0, "unrecognized dimensionality");
  return -1;
}

int Cells::id(const std::vector<double>& scaled_coord) const {
  ASSERT(scaled_coord.size() == num_.size(), "size error");
  int cell = 0;
  std::vector<int> cells(scaled_coord.size());
  for (int dim = 0; dim < static_cast<int>(cells.size()); ++dim) {
    ASSERT(std::abs(scaled_coord[dim]) <= 0.5,
      MAX_PRECISION << scaled_coord[dim] << " is not "
      << "scaled coordinates");
    cells[dim] = static_cast<int>(
      num_[dim]*(scaled_coord[dim] + 0.5)) % num_[dim];
    double prod = cells[dim];
    for (int dim2 = 0; dim2 < dim; ++dim2) {
      prod *= num_[dim2];
    }
    cell += prod;
  }
  ASSERT( (cell >= 0) and (cell < num_total()),
    "cell(" << cell << ")");
  return cell;
}

int Cells::num_sites() const {
  int num = 0;
  for (const Select& sel : particles()) {
    num += sel.num_sites();
  }
  return num;
}

std::string Cells::str() const {
  std::stringstream ss;
  for (int cell = 0; cell < num_total(); ++cell) {
    const Select& select = particles_[cell];
    if (select.num_particles() != 0) {
      ss << "cell: " << cell << " p: " << select.str();
    }
  }
  return ss.str();
}

void Cells::build_neighbors_() {
  neighbor_.clear();
  if (num_.empty()) return;
  neighbor_.resize(num_total());
  if (static_cast<int>(num_.size()) == 3) {
    build_neighbors_3D_();
  } else if (static_cast<int>(num_.size()) == 2) {
    build_neighbors_2D_();
  } else {
    ASSERT(false, "unrecognized dimension(" << num_.size() << ")");
  }
}

// neighbor_ is rebuilt from num_, and only the occupied cells are serialized,
// because these were most of the checkpoint file with many cells.
void Cells::serialize(std::ostream& sstr) const {
  feasst_serialize_version(959, sstr);
  feasst_serialize(type_, sstr);
  feasst_serialize(num_, sstr);
  feasst_serialize(group_, sstr);
  feasst_serialize(static_cast<int>(particles_.size()), sstr);
  std::vector<int> occupied;
  for (int cell = 0; cell < static_cast<int>(particles_.size()); ++cell) {
    if (particles_[cell].num_particles() > 0) occupied.push_back(cell);
  }
  feasst_serialize(occupied, sstr);
  for (const int cell : occupied) {
    particles_[cell].serialize(sstr);
  }
}

Cells::Cells(std::istream& sstr) {
  const int version = feasst_deserialize_version(sstr);
  ASSERT(version == 959, "Cells changed in v0.26.0 to not store neighbors " <<
    "and empty cells, and checkpoint files of older versions cannot be " <<
    "restarted. Version: " << version);
  feasst_deserialize(&type_, sstr);
  feasst_deserialize(&num_, sstr);
  feasst_deserialize(&group_, sstr);
  int num_cells;
  feasst_deserialize(&num_cells, sstr);
  particles_.resize(num_cells);
  std::vector<int> occupied;
  feasst_deserialize(&occupied, sstr);
  for (const int cell : occupied) {
    particles_[cell] = Select(sstr);
  }
  if (num_cells > 0) build_neighbors_();
}

void Cells::update(const Select& select, const int cell_new, const int cell_old) {
  //ASSERT(cell_old < static_cast<int>(particles_.size()),
  //  "cell_old:" << cell_old << " >= number of cells:" << particles_.size());
  // skip if there are no longer that many cells
  if (cell_old < static_cast<int>(particles_.size())) {
    particles_[cell_old].remove(select);
    set_changed_(cell_old);
  }
  ASSERT(cell_new < static_cast<int>(particles_.size()),
    "cell_new:" << cell_new << " >= number of cells:" << particles_.size());
  particles_[cell_new].add(select);
  set_changed_(cell_new);
}

}  // namespace feasst
