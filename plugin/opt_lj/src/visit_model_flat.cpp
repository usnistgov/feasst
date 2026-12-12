#include <algorithm>
#include <array>
#include <cmath>  // rint, floor, sqrt, cbrt, erfc
#include <cstring>  // memcmp
#include <limits>
#include <numeric>
#include <vector>
#include "utils/include/compiler.h"
#include "utils/include/debug.h"
#include "utils/include/max_precision.h"
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/utils.h"  // find_in_list
#include "math/include/constants.h"
#include "math/include/table.h"
#include "configuration/include/group.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/configuration.h"
#include "system/include/model_two_body.h"
#include "system/include/visit_model_inner.h"
#include "opt_lj/include/visit_model_flat.h"

namespace feasst {

namespace {

// The energies are summed in LANES partial sums.
// Energy i is added to partial sum i % LANES, and the partial sums are added
// in a fixed order, such that the result does not depend on the vector width.
constexpr int LANES = 8;

// The cells are not used for fewer sites than this.
constexpr int MIN_SITES_FOR_CELLS = 64;
constexpr int MAX_CELLS_PER_DIMENSION = 256;

// Domain as required for the minimum image convention.
// The inverse length is zero if the dimension is not periodic.
struct Box {
  double lx, ly, lz, ilx, ily, ilz, xy, xz, yz;
  bool is_periodic;
  explicit Box(const Domain& domain) {
    lx = domain.side_length(0);
    ly = domain.side_length(1);
    lz = domain.side_length(2);
    ilx = domain.periodic(0) ? 1./lx : 0.;
    ily = domain.periodic(1) ? 1./ly : 0.;
    ilz = domain.periodic(2) ? 1./lz : 0.;
    xy = domain.xy();
    xz = domain.xz();
    yz = domain.yz();
    is_periodic = domain.periodic(0) && domain.periodic(1) &&
                  domain.periodic(2);
  }

  // Return the fractional coordinates in [0, 1) of a position in a periodic
  // domain that is centered on the origin, where
  // x = lx*sx + xy*sy + xz*sz, y = ly*sy + yz*sz and z = lz*sz.
  void fractional(const double x, const double y, const double z,
                  double * sx, double * sy, double * sz) const {
    const double fz = z/lz;
    const double fy = (y - yz*fz)/ly;
    const double fx = (x - xy*fy - xz*fz)/lx;
    *sx = wrap_(fx + 0.5);
    *sy = wrap_(fy + 0.5);
    *sz = wrap_(fz + 0.5);
  }

 private:
  static double wrap_(const double s) {
    const double wrapped = s - std::floor(s);
    // s - floor(s) rounds to 1 for a tiny negative s.
    return (wrapped < 1.) ? wrapped : 0.;
  }
};

// Return the squared distance of the separation after applying the minimum
// image convention, with the same operations in the same order as
// Domain::wrap_opt and Domain::wrap_triclinic_opt (including the sums of
// squares), such that the squared distances are the same unless a compiler
// contracts the operations differently (e.g., into fused multiply-adds).
template <bool TILTED>
inline double squared_distance(double dx, double dy, double dz,
                               const Box& box) {
  double r2 = 0.;
  if (TILTED) {
    const double nz = std::rint(dz*box.ilz);
    dz -= nz*box.lz;
    dy -= nz*box.yz;
    dx -= nz*box.xz;
    r2 += dz*dz;
    const double ny = std::rint(dy*box.ily);
    dy -= ny*box.ly;
    dx -= ny*box.xy;
    dx -= box.lx*std::rint(dx*box.ilx);
    r2 += dx*dx + dy*dy;
  } else {
    dx -= box.lx*std::rint(dx*box.ilx);
    r2 += dx*dx;
    dy -= box.ly*std::rint(dy*box.ily);
    r2 += dy*dy;
    dz -= box.lz*std::rint(dz*box.ilz);
    r2 += dz*dz;
  }
  return r2;
}

// Compute the squared distances between a position and num sites.
// The loop has no dependence between iterations and no branches.
// The cuboid and tilted loops are separate functions, and not a template, for
// FEASST_CLONES.
FEASST_CLONES
void squared_distances_cuboid(const double * FEASST_RESTRICT x,
                              const double * FEASST_RESTRICT y,
                              const double * FEASST_RESTRICT z,
                              const int num,
                              const double xi, const double yi, const double zi,
                              const Box& box,
                              double * FEASST_RESTRICT r2) {
  for (int i = 0; i < num; ++i) {
    r2[i] = squared_distance<false>(xi - x[i], yi - y[i], zi - z[i], box);
  }
}

FEASST_CLONES
void squared_distances_tilted(const double * FEASST_RESTRICT x,
                              const double * FEASST_RESTRICT y,
                              const double * FEASST_RESTRICT z,
                              const int num,
                              const double xi, const double yi, const double zi,
                              const Box& box,
                              double * FEASST_RESTRICT r2) {
  for (int i = 0; i < num; ++i) {
    r2[i] = squared_distance<true>(xi - x[i], yi - y[i], zi - z[i], box);
  }
}

template <bool TILTED>
inline void squared_distances(const double * x, const double * y,
    const double * z, const int num, const double xi, const double yi,
    const double zi, const Box& box, double * r2) {
  if (TILTED) {
    squared_distances_tilted(x, y, z, num, xi, yi, zi, box, r2);
  } else {
    squared_distances_cuboid(x, y, z, num, xi, yi, zi, box, r2);
  }
}

// Return the sum in a fixed order of LANES partial sums.
FEASST_CLONES
double sum_lanes(const double * FEASST_RESTRICT en, const int num) {
  double lane[LANES] = {0., 0., 0., 0., 0., 0., 0., 0.};
  const int num_full = num - num % LANES;
  for (int i = 0; i < num_full; i += LANES) {
    for (int k = 0; k < LANES; ++k) {
      lane[k] += en[i + k];
    }
  }
  for (int i = num_full; i < num; ++i) {
    lane[i - num_full] += en[i];
  }
  return ((lane[0] + lane[4]) + (lane[1] + lane[5])) +
         ((lane[2] + lane[6]) + (lane[3] + lane[7]));
}

// The values of the Domain that the cached rigid sites depends on.
std::array<double, 9> box_fingerprint(const Domain& domain) {
  std::array<double, 9> values;
  values.fill(0.);
  // The side lengths are read from the vector, which is inline.
  const std::vector<double>& sides = domain.side_lengths().coord();
  const int num = std::min(3, static_cast<int>(sides.size()));
  for (int dim = 0; dim < num; ++dim) {
    values[2*dim] = sides[dim];
    values[2*dim + 1] = domain.periodic(dim) ? 1. : 0.;
  }
  values[6] = domain.xy();
  values[7] = domain.xz();
  values[8] = domain.yz();
  return values;
}

// Return the smallest absolute value in the interval [lower, upper].
inline double min_abs(const double lower, const double upper) {
  if (lower > 0.) {
    return lower;
  } else if (upper < 0.) {
    return -upper;
  }
  return 0.;
}

// Return the non-negative remainder.
inline int modulo(const int value, const int num) {
  const int remainder = value % num;
  return (remainder < 0) ? remainder + num : remainder;
}

inline int floor_int(const double value) {
  return static_cast<int>(std::floor(value));
}

// The copy of a site that is not a physical site of a mobile particle in the
// group. Its squared distance is NaN, which is never within a cutoff.
const double ABSENT = std::numeric_limits<double>::quiet_NaN();

// Return true if the two arrays have the same bits (NaN included).
bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() ||
    std::memcmp(a.data(), b.data(), a.size()*sizeof(double)) == 0);
}

// The largest number of particle indices for pair energies.
constexpr int MAX_PAIR_PARTICLES = 4096;

// The energy of a particle is not found as the difference of its pair
// energies and those of its sites that are not selected if either is this
// large, so that the difference is accurate.
constexpr double LARGE_ENERGY = 1e10;

// Compute the energies of num squared distances within the cutoff with the
// terms, with the same operations as PairTerms::energy, except that the
// terms that are not used are not added.
FEASST_CLONES
void terms_energies(const PairTerms& terms, const bool use_lj,
    const bool use_coulomb, const double * FEASST_RESTRICT r2, const int num,
    double * FEASST_RESTRICT lj, double * FEASST_RESTRICT coulomb,
    double * FEASST_RESTRICT en) {
  for (int j = 0; j < num; ++j) {
    en[j] = 0.;
  }
  if (use_lj) {
    const double sigma_squared = terms.lj_sigma_squared;
    const double four_epsilon = terms.lj_four_epsilon;
    const double hard = terms.lj_hard_sphere_squared;
    const double r2min = std::max(hard, std::numeric_limits<double>::min());
    for (int j = 0; j < num; ++j) {
      const double rinv2 = sigma_squared/((r2[j] > r2min) ? r2[j] : r2min);
      const double rinv6 = rinv2*rinv2*rinv2;
      lj[j] = four_epsilon*rinv6*(rinv6 - 1.);
    }
    // As in the models, the shifts are applied after the hard sphere.
    for (int j = 0; j < num; ++j) {
      lj[j] = ((r2[j] < hard) | (r2[j] == 0.)) ? NEAR_INFINITY : lj[j];
    }
    if (terms.lj_force_shift) {
      const double shift = terms.lj_energy_shift;
      const double force_shift = terms.lj_force_shift_value;
      const double cutoff = terms.lj_cutoff;
      for (int j = 0; j < num; ++j) {
        const double distance = std::sqrt(std::abs(r2[j]));
        lj[j] = lj[j] - shift - (distance - cutoff)*force_shift;
      }
    } else if (terms.lj_shift) {
      const double shift = terms.lj_energy_shift;
      for (int j = 0; j < num; ++j) {
        lj[j] = lj[j] - shift;
      }
    }
    for (int j = 0; j < num; ++j) {
      en[j] += lj[j];
    }
  }
  if (use_coulomb) {
    const double prefactor = terms.coulomb_prefactor;
    const double hard = terms.coulomb_hard_sphere_squared;
    if (terms.coulomb_table) {
      const double max_cutoff = terms.coulomb_max_cutoff;
      for (int j = 0; j < num; ++j) {
        coulomb[j] = r2[j]/max_cutoff/max_cutoff;
      }
      terms.coulomb_table->forward_difference_interpolation(coulomb, num,
                                                            coulomb);
      for (int j = 0; j < num; ++j) {
        coulomb[j] = prefactor*coulomb[j];
      }
    } else {
      // Distances within the hard sphere, which are replaced below, are
      // increased to avoid infinite or undefined intermediate values.
      const double alpha = terms.coulomb_alpha;
      for (int j = 0; j < num; ++j) {
        const double r2j = (r2[j] < hard) ? hard : r2[j];
        const double distance = std::sqrt(std::abs(r2j));
        coulomb[j] = prefactor*std::erfc(alpha*distance)/distance;
      }
    }
    for (int j = 0; j < num; ++j) {
      coulomb[j] = (r2[j] < hard) ? NEAR_INFINITY : coulomb[j];
    }
    for (int j = 0; j < num; ++j) {
      en[j] += coulomb[j];
    }
  }
}

}  // namespace

FEASST_MAPPER(VisitModelFlat,);

VisitModelFlat::VisitModelFlat(argtype * args)
  : VisitModel(args) {
  class_name_ = "VisitModelFlat";
  rigid_particle_type_name_ = str("rigid_particle_type", args, "");
  rigid_energy_cache_ = boolean("rigid_energy_cache", args, true);
  mobile_pairs_ = boolean("mobile_pairs", args, true);
  pair_energies_ = boolean("pair_energies", args, true);
}
VisitModelFlat::VisitModelFlat(argtype args)
  : VisitModelFlat(&args) {
  feasst_check_all_used(args);
}

void VisitModelFlat::precompute(Configuration * config,
                                        ModelParams * params) {
  VisitModel::precompute(config, params);
  ASSERT(config->dimension() == 3, "VisitModelFlat requires 3 " <<
    "dimensions, but there are " << config->dimension());
  ASSERT(inner().class_name() == "VisitModelInner" && !inner().is_energy_map(),
    "VisitModelFlat does not support derived classes of " <<
    "VisitModelInner or EnergyMap.");
  rigid_particle_type_ = -1;
  if (!rigid_particle_type_name_.empty()) {
    rigid_particle_type_ =
      config->particle_name_to_type(rigid_particle_type_name_);
  }
  // The Model may have changed (e.g., its parameters were computed again).
  rebuild_ = true;
  mobile_ready_ = false;
  memo_model_ = NULL;
}

void VisitModelFlat::build_cache_(const Configuration& config,
    const int group_index, const ModelParams& model_params) {
  DEBUG("building cache of rigid sites");
  ASSERT(rigid_particle_type_ < config.num_particle_types(),
    "rigid_particle_type: " << rigid_particle_type_ << " is not " <<
    "recognized. Was precompute called?");
  const Select& select_all = config.group_select(group_index);
  const Box box(config.domain());

  // find the site types of all other particle types
  mobile_site_types_.clear();
  for (int ptype = 0; ptype < config.num_particle_types(); ++ptype) {
    if (ptype != rigid_particle_type_) {
      const ParticleFactory& types = config.particle_types();
      for (int site = 0; site < types.particle(ptype).num_sites(); ++site) {
        const int type = types.site_type(ptype, site);
        if (!find_in_list(type, mobile_site_types_)) {
          mobile_site_types_.push_back(type);
        }
      }
    }
  }

  // find the physical sites of the rigid particles in the group
  std::vector<int> part_indices, site_indices;
  rigid_site_types_.clear();
  rigid_parts_.clear();
  rigid_revisions_.clear();
  for (int select_index = 0;
       select_index < select_all.num_particles();
       ++select_index) {
    const int part_index = select_all.particle_index(select_index);
    const Particle& part = config.select_particle(part_index);
    if (part.type() == rigid_particle_type_) {
      rigid_parts_.push_back(part_index);
      rigid_revisions_.push_back(config.particle_revision(part_index));
      for (const int site_index : select_all.site_indices(select_index)) {
        if (config.select_site_is_physical(part_index, site_index)) {
          part_indices.push_back(part_index);
          site_indices.push_back(site_index);
          if (!find_in_list(config.select_site_type(part_index, site_index), rigid_site_types_)) {
            rigid_site_types_.push_back(config.select_site_type(part_index, site_index));
          }
        }
      }
    }
  }
  std::sort(rigid_site_types_.begin(), rigid_site_types_.end());
  const int num = static_cast<int>(part_indices.size());

  // Choose the number of cells from the largest cutoff between the mobile and
  // rigid sites, but with no less than about two sites per cell.
  num_cell_.assign(3, 1);
  double max_cutoff = 0.;
  const std::vector<std::vector<double> >& cutoffs =
    model_params.select(cutoff_index()).mixed_values();
  for (const int mobile_type : mobile_site_types_) {
    for (const int rigid_type : rigid_site_types_) {
      max_cutoff = std::max(max_cutoff, cutoffs[mobile_type][rigid_type]);
    }
  }
  if (box.is_periodic && num >= MIN_SITES_FOR_CELLS && max_cutoff > 0.) {
    const double volume = box.lx*box.ly*box.lz;
    const double width = std::max(0.5*max_cutoff, std::cbrt(2.*volume/num));
    const double lengths[3] = {box.lx, box.ly, box.lz};
    for (int dim = 0; dim < 3; ++dim) {
      num_cell_[dim] = std::max(1, std::min(MAX_CELLS_PER_DIMENSION,
        static_cast<int>(lengths[dim]/width)));
    }
  }
  const int num_cells = num_cell_[0]*num_cell_[1]*num_cell_[2];

  // sort the sites by cell, without changing the order within a cell
  std::vector<int> cells(num, 0);
  if (num_cells > 1) {
    const SiteArrays& sites = config.particles().site_arrays();
    for (int i = 0; i < num; ++i) {
      const int g = sites.first_site[part_indices[i]] + site_indices[i];
      double sx, sy, sz;
      box.fractional(sites.x[g], sites.y[g], sites.z[g], &sx, &sy, &sz);
      const int ix = std::min(num_cell_[0] - 1,
                              static_cast<int>(sx*num_cell_[0]));
      const int iy = std::min(num_cell_[1] - 1,
                              static_cast<int>(sy*num_cell_[1]));
      const int iz = std::min(num_cell_[2] - 1,
                              static_cast<int>(sz*num_cell_[2]));
      cells[i] = ix + num_cell_[0]*(iy + num_cell_[1]*iz);
    }
  }
  std::vector<int> order(num);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
    [&cells](const int a, const int b) { return cells[a] < cells[b]; });
  x_.resize(num);
  y_.resize(num);
  z_.resize(num);
  type_.resize(num);
  cache_part_index_.resize(num);
  cache_site_index_.resize(num);
  cell_begin_.assign(num_cells + 1, 0);
  for (int i = 0; i < num; ++i) {
    const int index = order[i];
    const SiteArrays& sites = config.particles().site_arrays();
    const int g = sites.first_site[part_indices[index]] + site_indices[index];
    x_[i] = sites.x[g];
    y_[i] = sites.y[g];
    z_[i] = sites.z[g];
    type_[i] = sites.type[g];
    cache_part_index_[i] = part_indices[index];
    cache_site_index_[i] = site_indices[index];
    ++cell_begin_[cells[index] + 1];
  }
  for (int cell = 0; cell < num_cells; ++cell) {
    cell_begin_[cell + 1] += cell_begin_[cell];
  }

  // work space
  const int num_site_types = config.num_site_types();
  r2_.resize(num);
  en_.resize(num);
  sel_r2_.resize(num + 1);
  sel_index_.resize(num + 1);
  lj_en_.resize(num);
  coulomb_en_.resize(num);
  cutoff_squared_.assign(num_site_types, -1.);
  num_type_.assign(num_site_types, 0);
  r2_type_.resize(num_site_types);
  for (const int rigid_type : rigid_site_types_) {
    // one more than the number of sites for the last, unused, element.
    r2_type_[rigid_type].resize(num + 1);
  }

  // the remembered energies are no longer valid.
  ++memo_epoch_;
  cache_group_index_ = group_index;
  rigid_num_ = (rigid_particle_type_ == -1) ? 0 :
    config.num_particles_of_type(rigid_particle_type_);
  cache_box_ = box_fingerprint(config.domain());
  rebuild_ = false;
}

bool VisitModelFlat::is_cache_valid_(const Configuration& config,
    const int group_index) const {
  if (rebuild_ || group_index != cache_group_index_ ||
      (rigid_particle_type_ != -1 &&
       config.num_particles_of_type(rigid_particle_type_) !=
         rigid_num_)) {
    return false;
  }
  const int num = static_cast<int>(rigid_parts_.size());
  for (int index = 0; index < num; ++index) {
    if (config.particle_revision(rigid_parts_[index]) !=
        rigid_revisions_[index]) {
      return false;
    }
  }
  return box_fingerprint(config.domain()) == cache_box_;
}

void VisitModelFlat::check_epoch_(const ModelTwoBody * model,
    const ModelParams& model_params) {
  const uint64_t revision = model_params.revision();
  if (model != memo_model_ || &model_params != memo_model_params_ ||
      revision != memo_params_revision_) {
    memo_model_ = model;
    memo_model_params_ = &model_params;
    memo_params_revision_ = revision;
    ++memo_epoch_;
  }
}

void VisitModelFlat::prepare_(const Configuration& config,
    const int group_index, const ModelTwoBody * model,
    const ModelParams& model_params) {
  if (!is_cache_valid_(config, group_index)) {
    build_cache_(config, group_index, model_params);
  }
  check_epoch_(model, model_params);
}

bool VisitModelFlat::is_rigid_in_(const Select& select,
    const Configuration& config) const {
  if (rigid_particle_type_ == -1) {
    return false;
  }
  for (const int part_index : select.particle_indices()) {
    if (config.select_particle(part_index).type() ==
        rigid_particle_type_) {
      return true;
    }
  }
  return false;
}

bool VisitModelFlat::is_mobile_interacting_(const int site_type,
    const ModelParams& model_params) const {
  const std::vector<double>& cutoff =
    model_params.select(cutoff_index()).mixed_values()[site_type];
  for (const int mobile_type : mobile_site_types_) {
    if (cutoff[mobile_type] != 0.) {
      return true;
    }
  }
  return false;
}

void VisitModelFlat::add_cells_(const int cell_begin,
                                        const int cell_end) {
  const int begin = cell_begin_[cell_begin];
  const int end = cell_begin_[cell_end];
  if (end > begin) {
    if (!segment_end_.empty() && segment_end_.back() == begin) {
      segment_end_.back() = end;
    } else {
      segment_begin_.push_back(begin);
      segment_end_.push_back(end);
    }
  }
}

/*
  A periodic image of a site in the cell with (unwrapped) indices kx, ky, kz
  has fractional coordinates within [k/n, (k+1)/n] in each dimension.
  With the fractional separation from the position, u, the separation is
    dz = lz*uz
    dy = ly*uy + yz*uz
    dx = lx*ux + xy*uy + xz*uz
  The layers of cells in z, then the rows of cells in y within each layer,
  and finally the range of cells in x within each row, are found from the
  intervals of these separations that may be within the distance.
  Each cell is added no more than once.
  The minimum image convention is applied later to the sites in these cells.
 */
void VisitModelFlat::segments_(const double xi, const double yi,
    const double zi, const double distance, const Configuration& config) {
  segment_begin_.clear();
  segment_end_.clear();
  const int nx = num_cell_[0], ny = num_cell_[1], nz = num_cell_[2];
  const int num_cells = nx*ny*nz;
  if (num_cells == 1) {
    add_cells_(0, 1);
    return;
  }
  const Box box(config.domain());
  double sx, sy, sz;
  box.fractional(xi, yi, zi, &sx, &sy, &sz);
  // increase the distance for round-off in the intervals.
  const double dist = distance*(1. + 1e-10) + 1e-10;
  const double dist_sq = dist*dist;
  const int kz_lower = floor_int((sz - dist/box.lz)*nz);
  const int kz_upper = floor_int((sz + dist/box.lz)*nz);
  if (kz_upper - kz_lower + 1 > nz) {
    add_cells_(0, num_cells);
    return;
  }
  for (int kz = kz_lower; kz <= kz_upper; ++kz) {
    const double uz0 = static_cast<double>(kz)/nz - sz;
    const double uz1 = static_cast<double>(kz + 1)/nz - sz;
    const double dz = min_abs(box.lz*uz0, box.lz*uz1);
    const double rho1_sq = dist_sq - dz*dz;
    if (rho1_sq < 0.) {
      continue;
    }
    const double rho1 = std::sqrt(rho1_sq);
    const double yz0 = std::min(box.yz*uz0, box.yz*uz1);
    const double yz1 = std::max(box.yz*uz0, box.yz*uz1);
    const double xz0 = std::min(box.xz*uz0, box.xz*uz1);
    const double xz1 = std::max(box.xz*uz0, box.xz*uz1);
    const int iz = modulo(kz, nz);
    int ky_lower = floor_int(((-rho1 - yz1)/box.ly + sy)*ny);
    int ky_upper = floor_int(((rho1 - yz0)/box.ly + sy)*ny);
    // If more than one image of a row may be within the distance, then each
    // row is added once and entirely.
    const bool is_all_rows = (ky_upper - ky_lower + 1 > ny);
    if (is_all_rows) {
      ky_lower = 0;
      ky_upper = ny - 1;
    }
    for (int ky = ky_lower; ky <= ky_upper; ++ky) {
      const int row = nx*(modulo(ky, ny) + ny*iz);
      bool is_entire_row = is_all_rows;
      int kx_lower = 0, kx_upper = 0;
      if (!is_entire_row) {
        const double uy0 = static_cast<double>(ky)/ny - sy;
        const double uy1 = static_cast<double>(ky + 1)/ny - sy;
        const double dy = min_abs(box.ly*uy0 + yz0, box.ly*uy1 + yz1);
        const double rho2_sq = rho1_sq - dy*dy;
        if (rho2_sq < 0.) {
          continue;
        }
        const double rho2 = std::sqrt(rho2_sq);
        const double x0 = std::min(box.xy*uy0, box.xy*uy1) + xz0;
        const double x1 = std::max(box.xy*uy0, box.xy*uy1) + xz1;
        kx_lower = floor_int(((-rho2 - x1)/box.lx + sx)*nx);
        kx_upper = floor_int(((rho2 - x0)/box.lx + sx)*nx);
        if (kx_upper - kx_lower + 1 >= nx) {
          is_entire_row = true;
        }
      }
      if (is_entire_row) {
        add_cells_(row, row + nx);
      } else {
        const int ix = modulo(kx_lower, nx);
        const int length = kx_upper - kx_lower + 1;
        if (ix + length <= nx) {
          add_cells_(row + ix, row + ix + length);
        } else {
          add_cells_(row + ix, row + nx);
          add_cells_(row, row + ix + length - nx);
        }
      }
    }
  }
}

template <bool TILTED>
double VisitModelFlat::site_rigid_energy_(const int part_index,
    const int site_index,
    const Configuration& config,
    ModelTwoBody * model,
    const ModelParams& model_params) {
  const SiteArrays& sites = config.particles().site_arrays();
  const int g = sites.first_site[part_index] + site_index;
  const double xi = sites.x[g], yi = sites.y[g], zi = sites.z[g];
  const int type1 = sites.type[g];
  const std::vector<double>& cutoffs =
    model_params.select(cutoff_index()).mixed_values()[type1];
  double max_cutoff = 0.;
  for (const int type2 : rigid_site_types_) {
    const double cutoff = cutoffs[type2];
    // A squared distance is never less than or equal to a negative number,
    // so pairs with a cutoff of zero are skipped.
    cutoff_squared_[type2] = (cutoff != 0.) ? cutoff*cutoff : -1.;
    max_cutoff = std::max(max_cutoff, std::abs(cutoff));
    num_type_[type2] = 0;
  }
  if (max_cutoff == 0.) {
    return 0.;
  }
  segments_(xi, yi, zi, max_cutoff, config);

  // If the model gives PairTerms, compute them with parameters per site.
  const FusedParams * fused = fused_params_(type1, model, model_params);
  if (fused) {
    return fused_energy_<TILTED>(xi, yi, zi, *fused, config);
  }

  // Compute the squared distances, and copy those within the cutoff into an
  // array for each type. The last element of each array is overwritten until
  // it is within the cutoff, without branches.
  const Box box(config.domain());
  const int num_segments = static_cast<int>(segment_begin_.size());
  const double * FEASST_RESTRICT cutoff_squared = cutoff_squared_.data();
  int * FEASST_RESTRICT num_type = num_type_.data();
  double * FEASST_RESTRICT r2 = r2_.data();
  for (int segment = 0; segment < num_segments; ++segment) {
    const int begin = segment_begin_[segment];
    const int num = segment_end_[segment] - begin;
    squared_distances<TILTED>(&x_[begin], &y_[begin], &z_[begin], num,
                              xi, yi, zi, box, r2);
    const int * FEASST_RESTRICT types = &type_[begin];
    for (int i = 0; i < num; ++i) {
      const int type2 = types[i];
      const int count = num_type[type2];
      r2_type_[type2][count] = r2[i];
      num_type[type2] = count + (r2[i] <= cutoff_squared[type2]);
    }
  }

  // the energies of each type are summed in a fixed order.
  double energy = 0.;
  for (const int type2 : rigid_site_types_) {
    const int num = num_type_[type2];
    if (num > 0) {
      model->energies(r2_type_[type2].data(), num, type1, type2, model_params,
                      en_.data());
      energy += sum_lanes(en_.data(), num);
    }
  }
  return energy;
}

double VisitModelFlat::site_rigid_energy_(const int part_index,
    const int site_index,
    const Configuration& config,
    ModelTwoBody * model,
    const ModelParams& model_params) {
  if (config.domain().is_tilted()) {
    return site_rigid_energy_<true>(part_index, site_index, config, model,
                                    model_params);
  }
  return site_rigid_energy_<false>(part_index, site_index, config, model,
                                   model_params);
}

void VisitModelFlat::build_mobile_(const Configuration& config) {
  mobile_ready_ = false;
  ++mobile_build_;
  ASSERT(cache_group_index_ != -1, "the rigid sites must be cached first");
  const int num_types = config.num_site_types();
  // the largest number of sites of each type in a mobile particle type or
  // mobile particle
  std::vector<int> block(num_types, 0), count(num_types);
  auto count_sites = [&](const ParticleFactory& particles, const int part) {
    std::fill(count.begin(), count.end(), 0);
    for (int site = 0; site < particles.particle(part).num_sites(); ++site) {
      ++count[particles.site_type(part, site)];
    }
    for (int type = 0; type < num_types; ++type) {
      block[type] = std::max(block[type], count[type]);
    }
  };
  for (int ptype = 0; ptype < config.num_particle_types(); ++ptype) {
    if (ptype != rigid_particle_type_) {
      count_sites(config.particle_types(), ptype);
    }
  }
  for (const int part : config.selection_of_all().particle_indices()) {
    const Particle& particle = config.select_particle(part);
    if (particle.type() != rigid_particle_type_) {
      count_sites(config.particles(), part);
    }
  }
  // Entries for all particles, including ghosts and the rigid particles, so
  // that the entries of a particle never move.
  num_parts_ = static_cast<int>(config.particle_revisions().size());
  copies_num_types_ = num_types;
  copies_.assign(num_types, TypeCopies());
  copy_types_.clear();
  slot_offset_.assign(num_types, 0);
  slots_per_particle_ = 0;
  int max_entries = 0;
  for (int type = 0; type < num_types; ++type) {
    if (block[type] > 0) {
      TypeCopies * copies = &copies_[type];
      copies->block = block[type];
      const int num_entries = num_parts_*block[type];
      copies->x.assign(num_entries, ABSENT);
      copies->y.assign(num_entries, ABSENT);
      copies->z.assign(num_entries, ABSENT);
      copies->owner.resize(num_entries);
      for (int entry = 0; entry < num_entries; ++entry) {
        copies->owner[entry] = entry/block[type];
      }
      copy_types_.push_back(type);
      slot_offset_[type] = slots_per_particle_;
      slots_per_particle_ += block[type];
      max_entries = std::max(max_entries, num_entries);
    }
  }
  // one more than the number of entries for the last, unused, element.
  for (std::vector<double> * work : {&mobile_r2_, &mobile_sel_r2_,
       &mobile_en_, &mobile_lj_, &mobile_coulomb_}) {
    work->resize(max_entries + 1);
  }
  mobile_sel_.resize(max_entries + 1);
  mobile_revisions_.assign(num_parts_, 0);
  for (int part = 0; part < num_parts_; ++part) {
    ASSERT(expected_copy_(config, part, &copy_new_), "particle: " << part <<
      " does not fit in the copies.");
    store_copy_(part, copy_new_);
    mobile_revisions_[part] = config.particle_revision(part);
  }
  mobile_revision_ = config.revision();

  // The pair energies are computed again when they are needed.
  pairs_enabled_ = pair_energies_ && mobile_pairs_ &&
    cache_group_index_ == 0 && num_parts_ <= MAX_PAIR_PARTICLES;
  pair_ready_ = false;
  mobile_terms_epoch_ = -1;
  if (pairs_enabled_) {
    pair_.assign(num_parts_*num_parts_, 0.);
    row_.assign(num_parts_, 0.);
    pair_clean_.assign(num_parts_, 0);
  } else {
    pair_.clear();
    pair_clean_.clear();
  }
  backup_.part = -1;
  pending_.part = -1;
  refresh_needed_ = false;
  mobile_ready_ = true;
}

bool VisitModelFlat::expected_copy_(const Configuration& config,
    const int part_index, std::vector<double> * copy,
    const bool as_present) const {
  copy->assign(3*slots_per_particle_, ABSENT);
  if (config.is_ghost(part_index) && !as_present) {
    return true;
  }
  const Particle& part = config.select_particle(part_index);
  const Group& group = config.group_select(cache_group_index_).group();
  if (part.type() == rigid_particle_type_ ||
      !group.is_in(part, part_index)) {
    return true;
  }
  slot_count_.assign(copies_num_types_, 0);
  for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
    const int type = config.select_site_type(part_index, site_index);
    if (type >= copies_num_types_ || copies_[type].block == 0 ||
        slot_count_[type] >= copies_[type].block) {
      return false;
    }
    const int slot = slot_offset_[type] + slot_count_[type];
    ++slot_count_[type];
    if (group.is_site_type_in(type) &&
        config.select_site_is_physical(part_index, site_index)) {
      (*copy)[3*slot] = config.select_site_coord(part_index, site_index, 0);
      (*copy)[3*slot + 1] = config.select_site_coord(part_index, site_index, 1);
      (*copy)[3*slot + 2] = config.select_site_coord(part_index, site_index, 2);
    }
  }
  return true;
}

void VisitModelFlat::stored_copy_(const int part_index,
    std::vector<double> * copy) const {
  copy->resize(3*slots_per_particle_);
  for (const int type : copy_types_) {
    const TypeCopies& copies = copies_[type];
    for (int k = 0; k < copies.block; ++k) {
      const int entry = part_index*copies.block + k;
      const int slot = slot_offset_[type] + k;
      (*copy)[3*slot] = copies.x[entry];
      (*copy)[3*slot + 1] = copies.y[entry];
      (*copy)[3*slot + 2] = copies.z[entry];
    }
  }
}

void VisitModelFlat::store_copy_(const int part_index,
    const std::vector<double>& copy) {
  for (const int type : copy_types_) {
    TypeCopies * copies = &copies_[type];
    for (int k = 0; k < copies->block; ++k) {
      const int entry = part_index*copies->block + k;
      const int slot = slot_offset_[type] + k;
      copies->x[entry] = copy[3*slot];
      copies->y[entry] = copy[3*slot + 1];
      copies->z[entry] = copy[3*slot + 2];
    }
  }
}

bool VisitModelFlat::is_absent_(const int part_index) const {
  for (const int type : copy_types_) {
    const TypeCopies& copies = copies_[type];
    for (int k = 0; k < copies.block; ++k) {
      if (!std::isnan(copies.x[part_index*copies.block + k])) {
        return false;
      }
    }
  }
  return true;
}

void VisitModelFlat::invalidate_pairs_() {
  ++num_pair_invalidations_;
  std::fill(pair_clean_.begin(), pair_clean_.end(), 0);
  backup_.part = -1;
  pending_.part = -1;
}

void VisitModelFlat::write_pair_row_(const int part_index,
    const double * row) {
  const int num = num_parts_;
  double * FEASST_RESTRICT pair_row = &pair_[part_index*num];
  for (int part = 0; part < num; ++part) {
    pair_row[part] = row[part];
  }
  pair_row[part_index] = 0.;
  for (int part = 0; part < num; ++part) {
    pair_[part*num + part_index] = pair_row[part];
  }
}

void VisitModelFlat::sync_mobile_(const Configuration& config,
    const int refresh_part) {
  refresh_needed_ = false;
  const std::vector<uint64_t>& revisions = config.particle_revisions();
  if (!mobile_ready_ ||
      revisions.size() != mobile_revisions_.size() ||
      config.num_site_types() != copies_num_types_) {
    build_mobile_(config);
    return;
  }
  if (config.revision() == mobile_revision_) {
    return;
  }
  // Compare the particles that changed since the copies were last compared,
  // or else all particles.
  if (!config.particles_changed_since(mobile_revision_, &changed_)) {
    changed_.clear();
    for (int part = 0; part < num_parts_; ++part) {
      changed_.push_back(part);
    }
  }
  // Update the copies, and find the particles whose copies changed.
  physical_changes_.clear();
  for (const int part : changed_) {
    if (mobile_revisions_[part] == revisions[part]) {
      continue;
    }
    if (!expected_copy_(config, part, &copy_new_)) {
      build_mobile_(config);
      return;
    }
    mobile_revisions_[part] = revisions[part];
    stored_copy_(part, &copy_old_);
    if (same_bits(copy_new_, copy_old_)) {
      continue;
    }
    if (pairs_enabled_) {
      physical_changes_.push_back(part);
      if (part == refresh_part && backup_.part != part &&
          pair_clean_[part]) {
        // Keep the row and copy before the change. A row that is not clean
        // is not kept, because restoring it would also write its stale
        // energies into the rows of other particles that are clean.
        backup_.part = part;
        backup_.copy = copy_old_;
        backup_.row.assign(pair_.begin() + part*num_parts_,
                           pair_.begin() + (part + 1)*num_parts_);
      }
    }
    store_copy_(part, copy_new_);
  }
  mobile_revision_ = config.revision();
  if (physical_changes_.empty()) {
    return;
  }

  // The pair energies of a particle that changed are known if it is absent
  // (zero), if it returned to the copy of its backup, if it was added with
  // the copy of its pending row, or if its row is computed next (the
  // refresh_part). Otherwise, they are all computed again when needed.
  // The rows of absent particles are written last, because the others may
  // have been stored before these particles changed.
  bool invalidate = false;
  bool is_restored = false, is_pending_added = false;
  for (const int part : physical_changes_) {
    if (is_absent_(part)) {
      continue;
    }
    stored_copy_(part, &copy_new_);
    if (backup_.part == part && same_bits(copy_new_, backup_.copy)) {
      write_pair_row_(part, backup_.row.data());
      pair_clean_[part] = 1;
      is_restored = true;
      ++num_pair_restores_;
    } else if (pending_.part == part && same_bits(copy_new_, pending_.copy)) {
      write_pair_row_(part, pending_.row.data());
      pair_clean_[part] = 1;
      is_pending_added = true;
    } else if (part == refresh_part) {
      pair_clean_[part] = 0;
      refresh_needed_ = true;
    } else {
      invalidate = true;
    }
  }
  if (invalidate) {
    invalidate_pairs_();
  }
  for (const int part : physical_changes_) {
    if (is_absent_(part)) {
      std::fill(row_.begin(), row_.end(), 0.);
      write_pair_row_(part, row_.data());
      pair_clean_[part] = 1;
    }
  }
  // The stored rows of the backup and pending particles are used once, and
  // are no longer valid after another particle changed, or after the
  // pending particle changed otherwise.
  if (is_restored) {
    backup_.part = -1;
  }
  if (is_pending_added) {
    pending_.part = -1;
  }
  for (const int part : physical_changes_) {
    if (part != backup_.part) {
      backup_.part = -1;
    }
    if (part != pending_.part || !is_pending_added) {
      pending_.part = -1;
    }
  }
}

void VisitModelFlat::prepare_mobile_terms_(
    const Configuration& config,
    ModelTwoBody * model,
    const ModelParams& model_params) {
  // The pair energies also depend on the Domain, which is in the epoch:
  // the rigid sites are cached again if the Domain changed (see
  // is_cache_valid_), which starts a new epoch.
  if (mobile_terms_epoch_ == memo_epoch_ &&
      mobile_terms_build_ == mobile_build_) {
    return;
  }
  mobile_terms_epoch_ = memo_epoch_;
  mobile_terms_build_ = mobile_build_;
  const int num_types = copies_num_types_;
  mobile_terms_.assign(num_types*num_types, MobileTerms());
  mobile_terms_exact_ = true;
  const std::vector<std::vector<double> >& cutoffs =
    model_params.select(cutoff_index()).mixed_values();
  for (int type1 = 0; type1 < num_types; ++type1) {
    for (const int type2 : copy_types_) {
      MobileTerms * terms = &mobile_terms_[type1*num_types + type2];
      const double cutoff = cutoffs[type1][type2];
      // As for the rigid particles, a cutoff of zero is skipped.
      if (cutoff == 0.) {
        continue;
      }
      terms->cutoff_squared = cutoff*cutoff;
      if (model->pair_terms(type1, type2, model_params, &terms->terms)) {
        const PairTerms& pair = terms->terms;
        terms->lj = pair.lj && (pair.lj_four_epsilon != 0. ||
          pair.lj_hard_sphere_squared != 0. || pair.lj_energy_shift != 0. ||
          (pair.lj_force_shift && pair.lj_force_shift_value != 0.));
        terms->coulomb = pair.coulomb && pair.coulomb_prefactor != 0.;
        terms->kind = (terms->lj || terms->coulomb) ? TERMS : SKIP;
      } else {
        terms->kind = GENERIC;
        if (find_in_list(type1, copy_types_)) {
          mobile_terms_exact_ = false;
        }
      }
    }
  }
  // The pair energies are computed again for a new epoch.
  pair_ready_ = pairs_enabled_ && mobile_terms_exact_;
  if (pairs_enabled_) {
    invalidate_pairs_();
  }
}

template <bool TILTED>
double VisitModelFlat::type_energy_(const double xi,
    const double yi, const double zi, const int type1, const int type2,
    const int first_part, const int exclude_part, ModelTwoBody * model,
    const ModelParams& model_params, const Domain& domain, double * row) {
  const MobileTerms& terms = mobile_terms_[type1*copies_num_types_ + type2];
  const TypeCopies& copies = copies_[type2];
  const int block = copies.block;
  const int num_entries = num_parts_*block;
  // the ranges of entries, without the excluded particle
  int range_begin[2], range_end[2], num_ranges = 0;
  const int begin = std::min(num_entries, first_part*block);
  if (exclude_part >= first_part && exclude_part < num_parts_) {
    if (exclude_part*block > begin) {
      range_begin[num_ranges] = begin;
      range_end[num_ranges++] = exclude_part*block;
    }
    if ((exclude_part + 1)*block < num_entries) {
      range_begin[num_ranges] = (exclude_part + 1)*block;
      range_end[num_ranges++] = num_entries;
    }
  } else if (begin < num_entries) {
    range_begin[num_ranges] = begin;
    range_end[num_ranges++] = num_entries;
  }

  // Select the entries within the cutoff, without branches.
  // Absent entries are NaN, and are never selected.
  const Box box(domain);
  const double cutoff_squared = terms.cutoff_squared;
  double * FEASST_RESTRICT r2 = mobile_r2_.data();
  double * FEASST_RESTRICT sel_r2 = mobile_sel_r2_.data();
  int * FEASST_RESTRICT sel = mobile_sel_.data();
  int num = 0;
  for (int range = 0; range < num_ranges; ++range) {
    const int first = range_begin[range];
    const int num_range = range_end[range] - first;
    squared_distances<TILTED>(&copies.x[first], &copies.y[first],
                              &copies.z[first], num_range, xi, yi, zi, box,
                              r2);
    for (int i = 0; i < num_range; ++i) {
      sel_r2[num] = r2[i];
      sel[num] = first + i;
      num += (r2[i] <= cutoff_squared);
    }
  }
  if (num == 0) {
    return 0.;
  }
  double * FEASST_RESTRICT en = mobile_en_.data();
  if (terms.kind == TERMS) {
    terms_energies(terms.terms, terms.lj, terms.coulomb, sel_r2, num,
                   mobile_lj_.data(), mobile_coulomb_.data(), en);
  } else {
    model->energies(sel_r2, num, type1, type2, model_params, en);
  }
  if (row) {
    const int * owner = copies.owner.data();
    for (int j = 0; j < num; ++j) {
      row[owner[sel[j]]] += en[j];
    }
  }
  return sum_lanes(en, num);
}

template <bool TILTED>
double VisitModelFlat::particle_mobile_energy_(const Particle& part,
    const std::vector<int>& site_indices, const int part_index,
    const int first_part, const Configuration& config, ModelTwoBody * model,
    const ModelParams& model_params, double * row) {
  double energy = 0.;
  for (const int site_index : site_indices) {
    if (!config.select_site_is_physical(part_index, site_index)) {
      continue;
    }
    const int type1 = config.select_site_type(part_index, site_index);
    const double coord[3] = {
      config.select_site_coord(part_index, site_index, 0),
      config.select_site_coord(part_index, site_index, 1),
      config.select_site_coord(part_index, site_index, 2)};
    for (const int type2 : copy_types_) {
      if (mobile_terms_[type1*copies_num_types_ + type2].kind != SKIP) {
        energy += type_energy_<TILTED>(coord[0], coord[1], coord[2], type1,
          type2, first_part, part_index, model, model_params, config.domain(),
          row);
      }
    }
  }
  return energy;
}

double VisitModelFlat::particle_mobile_energy_(const Particle& part,
    const std::vector<int>& site_indices, const int part_index,
    const int first_part, const Configuration& config, ModelTwoBody * model,
    const ModelParams& model_params, double * row) {
  if (config.domain().is_tilted()) {
    return particle_mobile_energy_<true>(part, site_indices, part_index,
      first_part, config, model, model_params, row);
  }
  return particle_mobile_energy_<false>(part, site_indices, part_index,
    first_part, config, model, model_params, row);
}

const VisitModelFlat::FusedParams *
VisitModelFlat::fused_params_(const int type1, ModelTwoBody * model,
    const ModelParams& model_params) {
  // The parameters are found again in a new epoch, when the rigid sites were
  // cached again, or the model or its parameters changed (see check_epoch_).
  if (static_cast<int>(fused_.size()) <= type1) {
    fused_.resize(type1 + 1);
  }
  FusedParams * fused = &fused_[type1];
  if (fused->epoch == memo_epoch_) {
    return fused->supported ? fused : NULL;
  }
  fused->epoch = memo_epoch_;
  fused->supported = false;
  if (rigid_site_types_.empty()) {
    return NULL;
  }
  // The terms with each rigid site type must have the same form.
  std::vector<PairTerms> terms(*std::max_element(rigid_site_types_.begin(),
    rigid_site_types_.end()) + 1);
  const PairTerms * form = NULL;
  for (const int type2 : rigid_site_types_) {
    PairTerms * pair = &terms[type2];
    if (!model->pair_terms(type1, type2, model_params, pair)) {
      return NULL;
    }
    if (!form) {
      form = pair;
    } else if (!pair->is_same_form(*form) ||
        (pair->coulomb &&
         (pair->coulomb_alpha != form->coulomb_alpha ||
          pair->coulomb_max_cutoff != form->coulomb_max_cutoff ||
          pair->coulomb_hard_sphere_squared !=
            form->coulomb_hard_sphere_squared))) {
      return NULL;
    }
  }
  fused->lj = form->lj;
  fused->lj_shift = form->lj_shift;
  fused->lj_force_shift = form->lj_force_shift;
  fused->coulomb = form->coulomb;
  fused->table = form->coulomb_table;
  fused->coulomb_max_cutoff = form->coulomb_max_cutoff;
  fused->coulomb_alpha = form->coulomb_alpha;
  fused->coulomb_hard_sphere_squared = form->coulomb_hard_sphere_squared;
  const int num = num_cached_sites();
  for (std::vector<double> * values : {&fused->cutoff_squared,
       &fused->sigma_squared, &fused->four_epsilon,
       &fused->hard_sphere_squared, &fused->r2min, &fused->shift,
       &fused->force_shift, &fused->cutoff, &fused->prefactor}) {
    values->resize(num);
  }
  const std::vector<double>& cutoffs =
    model_params.select(cutoff_index()).mixed_values()[type1];
  for (int site = 0; site < num; ++site) {
    const int type2 = type_[site];
    const PairTerms& pair = terms[type2];
    const double cutoff = cutoffs[type2];
    // As in site_rigid_energy_, a cutoff of zero is skipped.
    fused->cutoff_squared[site] = (cutoff != 0.) ? cutoff*cutoff : -1.;
    fused->sigma_squared[site] = pair.lj_sigma_squared;
    fused->four_epsilon[site] = pair.lj_four_epsilon;
    fused->hard_sphere_squared[site] = pair.lj_hard_sphere_squared;
    fused->r2min[site] = std::max(pair.lj_hard_sphere_squared,
                                  std::numeric_limits<double>::min());
    fused->shift[site] = pair.lj_energy_shift;
    fused->force_shift[site] = pair.lj_force_shift_value;
    fused->cutoff[site] = pair.lj_cutoff;
    fused->prefactor[site] = pair.coulomb_prefactor;
  }
  fused->supported = true;
  return fused;
}

template <bool TILTED>
double VisitModelFlat::fused_energy_(const double xi,
    const double yi, const double zi, const FusedParams& params,
    const Configuration& config) {
  // Select the sites within the cutoff, without branches.
  const Box box(config.domain());
  const int num_segments = static_cast<int>(segment_begin_.size());
  const double * FEASST_RESTRICT cutoff_squared =
    params.cutoff_squared.data();
  double * FEASST_RESTRICT r2 = r2_.data();
  double * FEASST_RESTRICT sel_r2 = sel_r2_.data();
  int * FEASST_RESTRICT sel_index = sel_index_.data();
  int num = 0;
  for (int segment = 0; segment < num_segments; ++segment) {
    const int begin = segment_begin_[segment];
    const int num_seg = segment_end_[segment] - begin;
    squared_distances<TILTED>(&x_[begin], &y_[begin], &z_[begin], num_seg,
                              xi, yi, zi, box, r2);
    for (int i = 0; i < num_seg; ++i) {
      sel_r2[num] = r2[i];
      sel_index[num] = begin + i;
      num += (r2[i] <= cutoff_squared[begin + i]);
    }
  }
  if (num == 0) {
    return 0.;
  }

  // The energy of each selected site, with the same operations as
  // PairTerms::energy. The selection by condition is in separate loops.
  double * FEASST_RESTRICT en = en_.data();
  for (int j = 0; j < num; ++j) {
    en[j] = 0.;
  }
  if (params.lj) {
    const double * FEASST_RESTRICT sigma_squared = params.sigma_squared.data();
    const double * FEASST_RESTRICT four_epsilon = params.four_epsilon.data();
    const double * FEASST_RESTRICT r2min = params.r2min.data();
    const double * FEASST_RESTRICT hard = params.hard_sphere_squared.data();
    double * FEASST_RESTRICT lj = lj_en_.data();
    for (int j = 0; j < num; ++j) {
      const int k = sel_index[j];
      const double r2j = sel_r2[j];
      const double rinv2 = sigma_squared[k]/((r2j > r2min[k]) ? r2j : r2min[k]);
      const double rinv6 = rinv2*rinv2*rinv2;
      lj[j] = four_epsilon[k]*rinv6*(rinv6 - 1.);
    }
    // As in the models, the shifts are applied after the hard sphere.
    for (int j = 0; j < num; ++j) {
      const double r2j = sel_r2[j];
      lj[j] = ((r2j < hard[sel_index[j]]) | (r2j == 0.)) ? NEAR_INFINITY :
              lj[j];
    }
    if (params.lj_force_shift) {
      const double * FEASST_RESTRICT shift = params.shift.data();
      const double * FEASST_RESTRICT force_shift = params.force_shift.data();
      const double * FEASST_RESTRICT cutoff = params.cutoff.data();
      for (int j = 0; j < num; ++j) {
        const int k = sel_index[j];
        const double distance = std::sqrt(std::abs(sel_r2[j]));
        lj[j] = lj[j] - shift[k] - (distance - cutoff[k])*force_shift[k];
      }
    } else if (params.lj_shift) {
      const double * FEASST_RESTRICT shift = params.shift.data();
      for (int j = 0; j < num; ++j) {
        lj[j] = lj[j] - shift[sel_index[j]];
      }
    }
    for (int j = 0; j < num; ++j) {
      en[j] += lj[j];
    }
  }
  if (params.coulomb) {
    const double * FEASST_RESTRICT prefactor = params.prefactor.data();
    double * FEASST_RESTRICT coulomb = coulomb_en_.data();
    if (params.table) {
      const double max_cutoff = params.coulomb_max_cutoff;
      for (int j = 0; j < num; ++j) {
        coulomb[j] = sel_r2[j]/max_cutoff/max_cutoff;
      }
      params.table->forward_difference_interpolation(coulomb, num, coulomb);
      for (int j = 0; j < num; ++j) {
        coulomb[j] = prefactor[sel_index[j]]*coulomb[j];
      }
    } else {
      // Distances within the hard sphere, which are replaced below, are
      // increased to avoid infinite or undefined intermediate values.
      const double hard = params.coulomb_hard_sphere_squared;
      for (int j = 0; j < num; ++j) {
        const double r2j = (sel_r2[j] < hard) ? hard : sel_r2[j];
        const double distance = std::sqrt(std::abs(r2j));
        coulomb[j] = prefactor[sel_index[j]]*
          std::erfc(params.coulomb_alpha*distance)/distance;
      }
    }
    const double hard = params.coulomb_hard_sphere_squared;
    for (int j = 0; j < num; ++j) {
      coulomb[j] = (sel_r2[j] < hard) ? NEAR_INFINITY : coulomb[j];
    }
    for (int j = 0; j < num; ++j) {
      en[j] += coulomb[j];
    }
  }
  return sum_lanes(en, num);
}

void VisitModelFlat::compute(
    ModelTwoBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  DEBUG("VisitModelFlat selection");
  // If a rigid particle is in the selection, then the cache cannot be used.
  if (is_rigid_in_(selection, *config)) {
    rebuild_ = true;
    VisitModel::compute(model, model_params, selection, config, group_index);
    return;
  }
  zero_energy();
  init_relative_(config->domain());
  prepare_(*config, group_index, model, model_params);

  // interactions of the selection with the rigid particles
  double energy = 0.;
  bool is_mobile_interacting = false;
  for (int select1_index = 0;
       select1_index < selection.num_particles();
       ++select1_index) {
    const int part1_index = selection.particle_index(select1_index);
    const Particle& part1 = config->select_particle(part1_index);
    const std::vector<int>& site_indices =
      selection.site_indices(select1_index);

    // The energy may be remembered if all sites of the particle are selected
    // and physical, and their energies are given by PairTerms, which do not
    // depend on anything else that may change (e.g., the model index of
    // ModelExpanded). The energy depends only on the type and position of
    // each site.
    Memo * memo = NULL;
    bool is_remembered = false;
    int slot = 0;
    const bool has_rigid = !rigid_site_types_.empty();
    if (has_rigid && rigid_energy_cache_ && selection.num_particles() == 1 &&
        static_cast<int>(site_indices.size()) == part1.num_sites()) {
      coord_.clear();
      bool is_supported = true;
      for (int site_index = 0; site_index < part1.num_sites(); ++site_index) {
        if (!config->select_site_is_physical(part1_index, site_index) ||
            !fused_params_(config->select_site_type(part1_index, site_index), model, model_params)) {
          is_supported = false;
          break;
        }
        for (int dim = 0; dim < 3; ++dim) {
          coord_.push_back(config->select_site_coord(part1_index, site_index,
                                                     dim));
        }
        coord_.push_back(static_cast<double>(config->select_site_type(part1_index, site_index)));
      }
      if (is_supported) {
        if (static_cast<int>(memo_.size()) <= part1_index) {
          memo_.resize(part1_index + 1);
        }
        memo = &memo_[part1_index];
        if (memo->epoch != memo_epoch_ ||
            memo->particle_type != part1.type()) {
          memo->epoch = memo_epoch_;
          memo->particle_type = part1.type();
          memo->valid[0] = false;
          memo->valid[1] = false;
          memo->recent = 0;
        }
        for (const int try_slot : {memo->recent, 1 - memo->recent}) {
          if (memo->valid[try_slot] && memo->coord[try_slot] == coord_) {
            is_remembered = true;
            slot = try_slot;
            break;
          }
        }
        if (!is_remembered) {
          // replace the slot that is not valid, or was not used recently.
          slot = memo->valid[memo->recent] ? 1 - memo->recent : memo->recent;
        }
      }
    }

    if (!has_rigid) {
      // no interactions with rigid particles
    } else if (is_remembered) {
      energy += memo->energy[slot];
      memo->recent = slot;
    } else {
      double energy_part = 0.;
      for (const int site1_index : site_indices) {
        if (config->select_site_is_physical(part1_index, site1_index)) {
          energy_part += site_rigid_energy_(part1_index, site1_index, *config,
                                            model,
                                                model_params);
        }
      }
      energy += energy_part;
      if (memo) {
        memo->energy[slot] = energy_part;
        memo->coord[slot] = coord_;
        memo->valid[slot] = true;
        memo->recent = slot;
      }
    }
    if (!is_mobile_interacting) {
      for (const int site1_index : site_indices) {
        if (config->select_site_is_physical(part1_index, site1_index) &&
            is_mobile_interacting_(config->select_site_type(part1_index, site1_index), model_params)) {
          is_mobile_interacting = true;
          break;
        }
      }
    }
  }
  if ((energy_cutoff() != -1) && (energy > energy_cutoff())) {
    set_energy(energy);
    return;
  }

  // interactions of the selection with the other mobile particles.
  VisitModelInner * inner = get_inner_();
  if (is_mobile_interacting && mobile_pairs_ &&
      selection.num_particles() == 1) {
    const int part1_index = selection.particle_index(0);
    const Particle& part1 = config->select_particle(part1_index);
    const std::vector<int>& site_indices = selection.site_indices(0);
    // The sites that are not selected (e.g., the anchor of a pivot), which
    // are included in the row of pair energies of the particle.
    unselected_.clear();
    for (int site = 0; site < part1.num_sites(); ++site) {
      if (!find_in_list(site, site_indices)) {
        unselected_.push_back(site);
      }
    }
    // The copies are the same as the Configuration after they are
    // synchronized, including any particles that changed in earlier stages
    // of a trial. If the selected particle changed, its row is computed.
    sync_mobile_(*config, part1_index);
    prepare_mobile_terms_(*config, model, model_params);
    bool is_computed = false;
    if (pair_ready_ && part1_index < num_parts_ &&
        is_absent_(part1_index) && config->is_ghost(part1_index) &&
        unselected_.empty()) {
      // A particle that is added is computed as a ghost. Its row is kept in
      // case it is added at these positions.
      std::fill(row_.begin(), row_.end(), 0.);
      particle_mobile_energy_(part1, site_indices, part1_index, 0, *config,
        model, model_params, row_.data());
      energy += sum_lanes(row_.data(), num_parts_);
      is_computed = true;
      if (expected_copy_(*config, part1_index, &pending_.copy, true)) {
        pending_.part = part1_index;
        pending_.row = row_;
      }
    } else if (pair_ready_ && part1_index < num_parts_ &&
        !is_absent_(part1_index)) {
      if (pair_clean_[part1_index] && !refresh_needed_) {
        // The energy of the selected sites is the sum of the row, less that
        // of the other sites, unless they are too large for the difference
        // to be accurate (e.g., an overlap).
        const double all = sum_lanes(&pair_[part1_index*num_parts_],
                                     num_parts_);
        double others = 0.;
        if (!unselected_.empty()) {
          others = particle_mobile_energy_(part1, unselected_, part1_index,
            0, *config, model, model_params, NULL);
        }
        if (unselected_.empty() ||
            (std::abs(all) < LARGE_ENERGY &&
             std::abs(others) < LARGE_ENERGY)) {
          energy += all - others;
          ++num_pair_sums_;
          is_computed = true;
        }
      } else {
        std::fill(row_.begin(), row_.end(), 0.);
        const double selected = particle_mobile_energy_(part1, site_indices,
          part1_index, 0, *config, model, model_params, row_.data());
        if (unselected_.empty()) {
          energy += sum_lanes(row_.data(), num_parts_);
        } else {
          particle_mobile_energy_(part1, unselected_, part1_index, 0,
            *config, model, model_params, row_.data());
          energy += selected;
        }
        write_pair_row_(part1_index, row_.data());
        pair_clean_[part1_index] = 1;
        is_computed = true;
      }
    }
    if (!is_computed) {
      energy += particle_mobile_energy_(part1, site_indices, part1_index, 0,
        *config, model, model_params, NULL);
    }
  } else if (is_mobile_interacting) {
    // as in VisitModel::compute except that the rigid particles are skipped.
    const Select& select_all = config->group_select(group_index);
    const bool is_old_config = is_old_config_(selection);
    for (int select2_index = 0;
         select2_index < select_all.num_particles();
         ++select2_index) {
      const int part2_index = select_all.particle_index(select2_index);
      if (config->select_particle(part2_index).type() !=
          rigid_particle_type_ &&
          !find_in_list(part2_index, selection.particle_indices())) {
        for (int select1_index = 0;
             select1_index < selection.num_particles();
             ++select1_index) {
          const int part1_index = selection.particle_index(select1_index);
          for (const int site1_index : selection.site_indices(select1_index)) {
            for (const int site2_index :
                 select_all.site_indices(select2_index)) {
              inner->compute(part1_index, site1_index, part2_index,
                             site2_index, config, model_params, model,
                             is_old_config, relative_.get(), pbc_.get());
              if ((energy_cutoff() != -1) &&
                  (energy + inner->energy() > energy_cutoff())) {
                set_energy(energy + inner->energy());
                return;
              }
            }
          }
        }
      }
    }
    if (selection.num_particles() > 1) {
      compute_between_selection(model, model_params, selection, config,
        is_old_config, relative_.get(), pbc_.get());
    }
  }
  set_energy(energy + inner->energy());
}

void VisitModelFlat::compute(
    ModelTwoBody * model,
    const ModelParams& model_params,
    Configuration * config,
    const int group_index) {
  DEBUG("VisitModelFlat entire config");
  zero_energy();
  init_relative_(config->domain());
  prepare_(*config, group_index, model, model_params);
  const Select& select_all = config->group_select(group_index);
  mobile_.clear();
  rigid_.clear();
  for (int select_index = 0;
       select_index < select_all.num_particles();
       ++select_index) {
    const int part_index = select_all.particle_index(select_index);
    if (config->select_particle(part_index).type() ==
        rigid_particle_type_) {
      rigid_.push_back(select_index);
    } else {
      mobile_.push_back(select_index);
    }
  }

  // interactions of the mobile particles with the rigid particles
  double energy = 0.;
  bool is_mobile_interacting = false;
  for (const int select_index : mobile_) {
    const int part_index = select_all.particle_index(select_index);
    for (const int site_index : select_all.site_indices(select_index)) {
      if (config->select_site_is_physical(part_index, site_index)) {
        if (!rigid_site_types_.empty()) {
          energy += site_rigid_energy_(part_index, site_index, *config, model,
                                           model_params);
        }
        if (!is_mobile_interacting) {
          is_mobile_interacting =
            is_mobile_interacting_(config->select_site_type(part_index, site_index), model_params);
        }
        if ((energy_cutoff() != -1) && (energy > energy_cutoff())) {
          set_energy(energy);
          return;
        }
      }
    }
  }

  // Interactions between mobile particles, each pair once, from the copies.
  // The pair energies are all stored.
  if (is_mobile_interacting && mobile_pairs_) {
    sync_mobile_(*config, -1);
    prepare_mobile_terms_(*config, model, model_params);
    if (pair_ready_) {
      std::fill(pair_.begin(), pair_.end(), 0.);
    }
    for (const int select_index : mobile_) {
      const int part_index = select_all.particle_index(select_index);
      const Particle& part = config->select_particle(part_index);
      if (pair_ready_) {
        std::fill(row_.begin(), row_.end(), 0.);
        energy += particle_mobile_energy_(part,
          select_all.site_indices(select_index), part_index, part_index + 1,
          *config, model, model_params, row_.data());
        for (int part2 = part_index + 1; part2 < num_parts_; ++part2) {
          pair_[part_index*num_parts_ + part2] = row_[part2];
          pair_[part2*num_parts_ + part_index] = row_[part2];
        }
      } else {
        energy += particle_mobile_energy_(part,
          select_all.site_indices(select_index), part_index, part_index + 1,
          *config, model, model_params, NULL);
      }
    }
    if (pair_ready_) {
      std::fill(pair_clean_.begin(), pair_clean_.end(), 1);
      backup_.part = -1;
    }
  }

  // Interactions between different particles of the rigid particles, and
  // interactions between mobile particles without copies, as in
  // VisitModel::compute.
  VisitModelInner * inner = get_inner_();
  for (const std::vector<int> * selects : {&rigid_, &mobile_}) {
    if (selects == &mobile_ && (!is_mobile_interacting || mobile_pairs_)) {
      continue;
    }
    const int num = static_cast<int>(selects->size());
    for (int index1 = 0; index1 < num - 1; ++index1) {
      const int select1_index = (*selects)[index1];
      const int part1_index = select_all.particle_index(select1_index);
      for (int index2 = index1 + 1; index2 < num; ++index2) {
        const int select2_index = (*selects)[index2];
        const int part2_index = select_all.particle_index(select2_index);
        for (const int site1_index : select_all.site_indices(select1_index)) {
          for (const int site2_index :
               select_all.site_indices(select2_index)) {
            inner->compute(part1_index, site1_index, part2_index, site2_index,
                           config, model_params, model, false,
                           relative_.get(), pbc_.get());
            if ((energy_cutoff() != -1) &&
                (energy + inner->energy() > energy_cutoff())) {
              set_energy(energy + inner->energy());
              return;
            }
          }
        }
      }
    }
  }
  set_energy(energy + inner->energy());
}

void VisitModelFlat::finalize(const Select& select,
                                      Configuration * config) {
  VisitModel::finalize(select, config);
  if (!rebuild_ && is_rigid_in_(select, *config)) {
    rebuild_ = true;
  }
  // The accepted positions are the new reference for the backup.
  backup_.part = -1;
}

void VisitModelFlat::change_volume(const double delta_volume,
    const int dimension, Configuration * config) {
  rebuild_ = true;
  mobile_ready_ = false;
}

void VisitModelFlat::synchronize_(const VisitModel& visit,
                                          const Select& perturbed) {
  VisitModel::synchronize_(visit, perturbed);
  rebuild_ = true;
  mobile_ready_ = false;
}

void VisitModelFlat::check(const Configuration& config) const {
  VisitModel::check(config);
  // The copies of the mobile sites of each particle with the same revision
  // as the Configuration must be the same as the Configuration.
  // The others are copied again before they are used.
  if (mobile_ready_ && config.particle_revisions().size() ==
                       mobile_revisions_.size() &&
      config.num_site_types() == copies_num_types_) {
    std::vector<double> expected, stored;
    for (int part = 0; part < num_parts_; ++part) {
      if (mobile_revisions_[part] == config.particle_revision(part)) {
        const bool fits = expected_copy_(config, part, &expected);
        stored_copy_(part, &stored);
        ASSERT(fits && same_bits(expected, stored), "The copies of the " <<
          "mobile sites of particle: " << part << " are not the same as " <<
          "in the Configuration, but the particle has the same revision.");
      }
    }
  }
  // The cached rigid sites must be the same as the Configuration if it is still
  // valid. Otherwise, it is cached again before it is used.
  if (cache_group_index_ == -1 ||
      !is_cache_valid_(config, cache_group_index_)) {
    return;
  }
  const Select& select_all = config.group_select(cache_group_index_);
  int num = 0;
  for (int select_index = 0;
       select_index < select_all.num_particles();
       ++select_index) {
    const int part_index = select_all.particle_index(select_index);
    const Particle& part = config.select_particle(part_index);
    if (part.type() == rigid_particle_type_) {
      for (const int site_index : select_all.site_indices(select_index)) {
        if (config.select_site_is_physical(part_index, site_index)) {
          ++num;
        }
      }
    }
  }
  ASSERT(num == num_cached_sites(), "The number of rigid sites in the " <<
    "configuration: " << num << " is not the same as the number that were " <<
    "cached: " << num_cached_sites() << ", but the rigid particles have " <<
    "the same revisions.");
  Position site_pos;
  for (int i = 0; i < num_cached_sites(); ++i) {
    const Particle& part = config.select_particle(cache_part_index_[i]);
    ASSERT(part.type() == rigid_particle_type_, "The particle type: " <<
      part.type() << " of a cached site changed.");
    config.select_site_position(cache_part_index_[i], cache_site_index_[i],
                                &site_pos);
    const std::vector<double>& coord = site_pos.coord();
    const int part_index = cache_part_index_[i];
    const int site_index = cache_site_index_[i];
    ASSERT(config.select_site_is_physical(part_index, site_index) &&
           config.select_site_type(part_index, site_index) == type_[i] &&
           coord[0] == x_[i] && coord[1] == y_[i] && coord[2] == z_[i],
      "The rigid site: " << cache_site_index_[i] << " of particle: " <<
      cache_part_index_[i] << " at position: " << feasst_str(coord) <<
      " is not the same as cached: " << MAX_PRECISION << x_[i] << "," <<
      y_[i] << "," << z_[i] << ", but the rigid particles have the " <<
      "same revisions.");
  }
}

VisitModelFlat::VisitModelFlat(std::istream& istr)
  : VisitModel(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 4395, "unrecognized version: " << version);
  feasst_deserialize(&rigid_particle_type_name_, istr);
  feasst_deserialize(&rigid_particle_type_, istr);
  feasst_deserialize(&rigid_energy_cache_, istr);
  feasst_deserialize(&mobile_pairs_, istr);
  feasst_deserialize(&pair_energies_, istr);
}

void VisitModelFlat::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_visit_model_(ostr);
  feasst_serialize_version(4395, ostr);
  feasst_serialize(rigid_particle_type_name_, ostr);
  feasst_serialize(rigid_particle_type_, ostr);
  feasst_serialize(rigid_energy_cache_, ostr);
  feasst_serialize(mobile_pairs_, ostr);
  feasst_serialize(pair_energies_, ostr);
}

}  // namespace feasst
