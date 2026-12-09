#include <algorithm>
#include <array>
#include <cmath>  // rint, sqrt
#include <limits>
#include <vector>
#include "utils/include/compiler.h"
#include "utils/include/debug.h"
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/utils.h"  // find_in_list
#include "utils/include/max_precision.h"
#include "math/include/position.h"
#include "configuration/include/group.h"
#include "configuration/include/particle.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/configuration.h"
#include "system/include/cells.h"
#include "system/include/model_two_body.h"
#include "system/include/model_three_body.h"
#include "system/include/visit_model_inner.h"
#include "many_body/include/stillinger_weber.h"
#include "many_body/include/visit_model_cell_opt_sw.h"

namespace feasst {

namespace {

// Domain as required for the minimum image convention.
// The inverse length is zero if the dimension is not periodic.
struct Box {
  double lx, ly, lz, ilx, ily, ilz, xy, xz, yz;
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
  }
};

// Compute the separations from a central position to num sites after applying
// the minimum image convention in the same order as Domain::wrap_opt.
// The periodic image is found by multiplication with the inverse of the
// side length instead of division, which may only select a different image
// when a separation is within round-off of half the periodic length.
template <bool TILTED>
void separations(const double * FEASST_RESTRICT x,
                 const double * FEASST_RESTRICT y,
                 const double * FEASST_RESTRICT z,
                 const int num,
                 const double xc, const double yc, const double zc,
                 const Box& box,
                 double * FEASST_RESTRICT dxs,
                 double * FEASST_RESTRICT dys,
                 double * FEASST_RESTRICT dzs,
                 double * FEASST_RESTRICT r2s) {
  for (int i = 0; i < num; ++i) {
    double dx = x[i] - xc;
    double dy = y[i] - yc;
    double dz = z[i] - zc;
    if (TILTED) {
      const double nz = std::rint(dz*box.ilz);
      dz -= nz*box.lz;
      dy -= nz*box.yz;
      dx -= nz*box.xz;
      const double ny = std::rint(dy*box.ily);
      dy -= ny*box.ly;
      dx -= ny*box.xy;
      dx -= box.lx*std::rint(dx*box.ilx);
    } else {
      dx -= box.lx*std::rint(dx*box.ilx);
      dy -= box.ly*std::rint(dy*box.ily);
      dz -= box.lz*std::rint(dz*box.ilz);
    }
    dxs[i] = dx;
    dys[i] = dy;
    dzs[i] = dz;
    r2s[i] = dx*dx + dy*dy + dz*dz;
  }
}

// Apply the minimum image convention to one separation, as above.
inline void min_image(const Box& box, const bool tilted,
                      double * dx, double * dy, double * dz) {
  if (tilted) {
    const double nz = std::rint(*dz*box.ilz);
    *dz -= nz*box.lz;
    *dy -= nz*box.yz;
    *dx -= nz*box.xz;
    const double ny = std::rint(*dy*box.ily);
    *dy -= ny*box.ly;
    *dx -= ny*box.xy;
    *dx -= box.lx*std::rint(*dx*box.ilx);
  } else {
    *dx -= box.lx*std::rint(*dx*box.ilx);
    *dy -= box.ly*std::rint(*dy*box.ily);
    *dz -= box.lz*std::rint(*dz*box.ilz);
  }
}

// The values of the Domain that the cells and sums depend on.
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

// Number of sums for each particle: s, v (3) and the symmetric Q (6).
constexpr int NUM_SUMS = 10;

// Number of updates of the sums before they are computed again from the
// Configuration.
constexpr int MAX_UPDATES = 100000;

// Add a term with the given radial part and unit vector to the sums.
inline void add_term(const double g, const double ux, const double uy,
                     const double uz, double * sums) {
  sums[0] += g;
  sums[1] += g*ux;
  sums[2] += g*uy;
  sums[3] += g*uz;
  sums[4] += g*ux*ux;
  sums[5] += g*uy*uy;
  sums[6] += g*uz*uz;
  sums[7] += g*ux*uy;
  sums[8] += g*ux*uz;
  sums[9] += g*uy*uz;
}

}  // namespace

FEASST_MAPPER(VisitModelCellOptSW,);

VisitModelCellOptSW::VisitModelCellOptSW(argtype * args)
  : VisitModelCell(args) {
  class_name_ = "VisitModelCellOptSW";
  central_sums_ = boolean("central_sums", args, true);
}
VisitModelCellOptSW::VisitModelCellOptSW(argtype args)
  : VisitModelCellOptSW(&args) {
  feasst_check_all_used(args);
}

bool VisitModelCellOptSW::copy_cells_(const std::vector<int>& cells,
    const int exclude_part, const int type, const Configuration& config) {
  bool is_one_type = true;
  const std::vector<Select>& particles = this->cells().particles();
  for (const int cell : cells) {
    if (cell_stamp_[cell] != stamp_) {
      cell_stamp_[cell] = stamp_;
      const Select& select = particles[cell];
      for (int select_index = 0;
           select_index < select.num_particles();
           ++select_index) {
        const int part_index = select.particle_index(select_index);
        if (part_index != exclude_part) {
          for (const int site_index : select.site_indices(select_index)) {
            if (config.select_site_is_physical(part_index, site_index)) {
              if (config.select_site_type(part_index, site_index) != type) {
                is_one_type = false;
              }
              const double coord[3] = {
                config.select_site_coord(part_index, site_index, 0),
                config.select_site_coord(part_index, site_index, 1),
                config.select_site_coord(part_index, site_index, 2)};
              x_.push_back(coord[0]);
              y_.push_back(coord[1]);
              z_.push_back(coord[2]);
              part_.push_back(part_index);
              cell_.push_back(cell);
            }
          }
        }
      }
    }
  }
  return is_one_type;
}

template <bool TILTED>
void VisitModelCellOptSW::separations_(const double xc, const double yc,
    const double zc, const Configuration& config) {
  const Box box(config.domain());
  const int num = static_cast<int>(x_.size());
  if (static_cast<int>(r2_.size()) < num) {
    dx_.resize(num);
    dy_.resize(num);
    dz_.resize(num);
    r2_.resize(num);
  }
  separations<TILTED>(x_.data(), y_.data(), z_.data(), num, xc, yc, zc, box,
                      dx_.data(), dy_.data(), dz_.data(), r2_.data());
}

void VisitModelCellOptSW::separations_(const double xc, const double yc,
    const double zc, const Configuration& config) {
  if (config.domain().is_tilted()) {
    separations_<true>(xc, yc, zc, config);
  } else {
    separations_<false>(xc, yc, zc, config);
  }
}

void VisitModelCellOptSW::compute(
    ModelThreeBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  DEBUG("VisitModelCellOptSW selection");
  const StillingerWeber * sw = NULL;
  if (model->class_name() == "StillingerWeber") {
    sw = dynamic_cast<const StillingerWeber *>(model);
  }
  if (central_sums_ && sw) {
    remember_model_(sw, model_params);
  }
  // The cells and sums are consistent with the Configuration, except for the
  // selection.
  ensure_consistent_(config, selection.particle_indices());
  if (!sw ||
      selection.num_particles() != 1 ||
      selection.num_sites() != 1 ||
      config->dimension() != 3 ||
      get_inner_()->is_energy_map()) {
    VisitModelCell::compute(model, model_params, selection, config,
                            group_index);
    return;
  }
  const int part1_index = selection.particle_index(0);
  const int site1_index = selection.site_index(0, 0);
  zero_energy();
  if (!config->select_site_is_physical(part1_index, site1_index)) {
    return;
  }
  const int type = config->select_site_type(part1_index, site1_index);
  const Domain& domain = config->domain();
  const Cells& cells = this->cells();

  // use the sums over the neighbors of each site, if available.
  if (central_sums_ && sums_ready_ && type == sums_type_ &&
      compute_with_sums_(part1_index, site1_index, model, model_params,
                         *config)) {
    return;
  }

  // start a new stamp so that no cells are considered as copied.
  if (static_cast<int>(cell_stamp_.size()) != cells.num_total() ||
      stamp_ == std::numeric_limits<int>::max()) {
    cell_stamp_.assign(cells.num_total(), 0);
    stamp_ = 0;
  }
  ++stamp_;
  x_.clear();
  y_.clear();
  z_.clear();
  part_.clear();
  cell_.clear();

  // find the neighbors of the selected site
  const double coord1[3] = {
    config->select_site_coord(part1_index, site1_index, 0),
    config->select_site_coord(part1_index, site1_index, 1),
    config->select_site_coord(part1_index, site1_index, 2)};
  const int cell1 = cell_id_opt_(*config, part1_index, site1_index);
  bool is_one_type = copy_cells_(cells.neighbor()[cell1], part1_index, type,
                                 *config);
  if (!is_one_type) {
    VisitModelCell::compute(model, model_params, selection, config,
                            group_index);
    return;
  }
  const double cutoff =
    model_params.select(cutoff_index()).mixed_values()[type][type];
  const double cutoff_squared = cutoff*cutoff;
  ModelTwoBody * two_body = model->get_two_body();
  double energy_two_body = 0.;
  separations_(coord1[0], coord1[1], coord1[2], *config);
  const int num_first = static_cast<int>(x_.size());
  nindex_.clear();
  nux_.clear();
  nuy_.clear();
  nuz_.clear();
  nrad_.clear();
  for (int index = 0; index < num_first; ++index) {
    const double r2 = r2_[index];
    if (r2 <= cutoff_squared) {
      energy_two_body += two_body->energy(r2, type, type, model_params);
    }
    // A pair at zero distance has no three-body terms.
    if (r2 <= cutoff_squared && r2 > 0.) {
      const double distance = std::sqrt(r2);
      const double inv_distance = 1./distance;
      nindex_.push_back(index);
      nux_.push_back(dx_[index]*inv_distance);
      nuy_.push_back(dy_[index]*inv_distance);
      nuz_.push_back(dz_[index]*inv_distance);
      nrad_.push_back(sw->radial3body(distance, type, type, model_params));
    }
  }
  const int num_neigh = static_cast<int>(nindex_.size());

  // three-body with the selected site as the central site.
  const double cos_theta = sw->cos_sw_theta();
  double three_body = 0.;
  for (int j = 0; j < num_neigh - 1; ++j) {
    double sum = 0.;
    for (int k = j + 1; k < num_neigh; ++k) {
      const double dcos = nux_[j]*nux_[k] + nuy_[j]*nuy_[k] + nuz_[j]*nuz_[k]
                        - cos_theta;
      sum += nrad_[k]*dcos*dcos;
    }
    three_body += nrad_[j]*sum;
  }

  // copy the cells that neighbor each neighbor of the selected site.
  for (int j = 0; j < num_neigh; ++j) {
    // copy of the cell index because cell_ may be reallocated.
    const int cellj = cell_[nindex_[j]];
    if (!copy_cells_(cells.neighbor()[cellj], part1_index, type, *config)) {
      is_one_type = false;
    }
  }
  if (!is_one_type) {
    VisitModelCell::compute(model, model_params, selection, config,
                            group_index);
    return;
  }

  // three-body with each neighbor, j, of the selected site, i, as the central
  // site, for each neighbor, k, of j.
  const int num = static_cast<int>(x_.size());
  for (int j = 0; j < num_neigh; ++j) {
    const int jindex = nindex_[j];
    const int jpart = part_[jindex];
    separations_(x_[jindex], y_[jindex], z_[jindex], *config);
    // the unit vector from j to i is the opposite of from i to j.
    const double ux = -nux_[j], uy = -nuy_[j], uz = -nuz_[j];
    double sum = 0.;
    for (int k = 0; k < num; ++k) {
      const double r2 = r2_[k];
      if (r2 <= cutoff_squared && r2 > 0. && part_[k] != jpart) {
        const double distance = std::sqrt(r2);
        const double dcos = (ux*dx_[k] + uy*dy_[k] + uz*dz_[k])/distance
                          - cos_theta;
        sum += sw->radial3body(distance, type, type, model_params)*dcos*dcos;
      }
    }
    three_body += nrad_[j]*sum;
  }
  const double epsilon =
    model_params.select(epsilon_index()).mixed_values()[type][type];
  set_energy(energy_two_body + sw->sw_lambda()*epsilon*three_body);
}

void VisitModelCellOptSW::remember_model_(const StillingerWeber * sw,
    const ModelParams& model_params) {
  const uint64_t revision = model_params.revision();
  if (sw != sw_ || &model_params != sw_params_ ||
      revision != sw_params_revision_) {
    sums_ready_ = false;
    sw_ = sw;
    sw_params_ = &model_params;
    sw_params_revision_ = revision;
  }
}

void VisitModelCellOptSW::set_params_(const int type) {
  sums_type_ = type;
  sums_cutoff_ =
    sw_params_->select(cutoff_index()).mixed_values()[type][type];
}

bool VisitModelCellOptSW::neighbors_(const double xc, const double yc,
    const double zc, const int exclude_part, const Configuration& config) {
  x_.clear();
  y_.clear();
  z_.clear();
  part_.clear();
  Position center({xc, yc, zc});
  const int cell = cell_id_opt_(config.domain(), center);
  const std::vector<Select>& particles = this->cells().particles();
  const int num_stored = static_cast<int>(has_.size());
  for (const int neighbor_cell : this->cells().neighbor()[cell]) {
    for (const int part_index : particles[neighbor_cell].particle_indices()) {
      if (part_index != exclude_part) {
        if (part_index >= num_stored || !has_[part_index]) {
          return false;
        }
        x_.push_back(px_[part_index]);
        y_.push_back(py_[part_index]);
        z_.push_back(pz_[part_index]);
        part_.push_back(part_index);
      }
    }
  }
  separations_(xc, yc, zc, config);
  npart_.clear();
  nr2_.clear();
  nux_.clear();
  nuy_.clear();
  nuz_.clear();
  nrad_.clear();
  const double cutoff_squared = sums_cutoff_*sums_cutoff_;
  const int num = static_cast<int>(x_.size());
  for (int index = 0; index < num; ++index) {
    const double r2 = r2_[index];
    if (r2 <= cutoff_squared) {
      npart_.push_back(part_[index]);
      nr2_.push_back(r2);
      if (r2 > 0.) {
        const double distance = std::sqrt(r2);
        const double inv_distance = 1./distance;
        nux_.push_back(dx_[index]*inv_distance);
        nuy_.push_back(dy_[index]*inv_distance);
        nuz_.push_back(dz_[index]*inv_distance);
        nrad_.push_back(sw_->radial3body(distance, sums_type_, sums_type_,
                                         *sw_params_));
      } else {
        // A pair at zero distance has no three-body terms.
        nux_.push_back(0.);
        nuy_.push_back(0.);
        nuz_.push_back(0.);
        nrad_.push_back(0.);
      }
    }
  }
  return true;
}

bool VisitModelCellOptSW::update_neighbors_(const double xc, const double yc,
    const double zc, const int part, const double sign,
    const Configuration& config) {
  if (!neighbors_(xc, yc, zc, part, config)) {
    return false;
  }
  const int num_neigh = static_cast<int>(npart_.size());
  for (int j = 0; j < num_neigh; ++j) {
    // the unit vector from the neighbor to the particle is the opposite.
    add_term(sign*nrad_[j], -nux_[j], -nuy_[j], -nuz_[j],
             &sums_[NUM_SUMS*npart_[j]]);
  }
  if (sign > 0.) {
    double * sums = &sums_[NUM_SUMS*part];
    for (int index = 0; index < NUM_SUMS; ++index) {
      sums[index] = 0.;
    }
    for (int j = 0; j < num_neigh; ++j) {
      add_term(nrad_[j], nux_[j], nuy_[j], nuz_[j], sums);
    }
  }
  return true;
}

void VisitModelCellOptSW::rebuild_sums_(const Configuration& config,
                                        const Select * removed) {
  sums_ready_ = false;
  if (!sw_ || !sw_params_ || sums_unsupported_) {
    return;
  }
  const Select& group = config.group_select(this->cells().group());
  int max_index = -1;
  for (const int part_index : group.particle_indices()) {
    max_index = std::max(max_index, part_index);
  }
  has_.assign(max_index + 1, 0);
  px_.resize(max_index + 1);
  py_.resize(max_index + 1);
  pz_.resize(max_index + 1);
  sums_.assign(NUM_SUMS*(max_index + 1), 0.);
  int type = -1;
  for (int select_index = 0;
       select_index < group.num_particles();
       ++select_index) {
    const int part_index = group.particle_index(select_index);
    if (removed && find_in_list(part_index, removed->particle_indices())) {
      continue;
    }
    // only particles with one physical site, all of the same type.
    const std::vector<int>& site_indices = group.site_indices(select_index);
    if (static_cast<int>(site_indices.size()) != 1) {
      sums_unsupported_ = true;
      return;
    }
    if (!config.select_site_is_physical(part_index, site_indices[0])) {
      // Usually temporary (e.g., in a trial), so the sums are made again
      // later (e.g., in finalize).
      return;
    }
    if (type != -1 && type != config.select_site_type(part_index, site_indices[0])) {
      sums_unsupported_ = true;
      return;
    }
    type = config.select_site_type(part_index, site_indices[0]);
    px_[part_index] = config.select_site_coord(part_index, site_indices[0], 0);
    py_[part_index] = config.select_site_coord(part_index, site_indices[0], 1);
    pz_[part_index] = config.select_site_coord(part_index, site_indices[0], 2);
    has_[part_index] = 1;
  }
  sums_type_ = -1;
  if (type != -1) {
    set_params_(type);
    for (int part_index = 0; part_index <= max_index; ++part_index) {
      if (has_[part_index]) {
        if (!neighbors_(px_[part_index], py_[part_index], pz_[part_index],
                        part_index, config)) {
          // the cells are not consistent with the group.
          sums_unsupported_ = true;
          return;
        }
        double * sums = &sums_[NUM_SUMS*part_index];
        const int num_neigh = static_cast<int>(npart_.size());
        for (int j = 0; j < num_neigh; ++j) {
          add_term(nrad_[j], nux_[j], nuy_[j], nuz_[j], sums);
        }
      }
    }
  }
  num_updates_ = 0;
  sums_ready_ = true;
}

void VisitModelCellOptSW::update_sums_(const Select& select,
                                       const Configuration& config) {
  const int part_index = select.particle_index(0);
  const bool is_removed = (select.trial_state() == 2);
  const Particle& part = config.select_particle(part_index);
  const Group& group = config.group_select(this->cells().group()).group();
  if (!group.is_in(part, part_index)) {
    return;
  }
  const bool has_old = part_index < static_cast<int>(has_.size()) &&
                       has_[part_index];
  int site_index = -1;
  if (!is_removed) {
    for (int candidate_index = 0; candidate_index < part.num_sites();
         ++candidate_index) {
      if (group.is_site_type_in(
          config.select_site_type(part_index, candidate_index))) {
        if (site_index != -1) {
          // more than one site in the group.
          sums_unsupported_ = true;
          sums_ready_ = false;
          return;
        }
        if (!config.select_site_is_physical(part_index, candidate_index)) {
          // made again later, as in rebuild_sums_.
          sums_ready_ = false;
          return;
        }
        site_index = candidate_index;
      }
    }
    if (site_index == -1) {
      return;
    }
    if (sums_type_ == -1) {
      set_params_(config.select_site_type(part_index, site_index));
    } else if (config.select_site_type(part_index, site_index) != sums_type_) {
      sums_unsupported_ = true;
      sums_ready_ = false;
      return;
    }
    const double coord[3] = {
      config.select_site_coord(part_index, site_index, 0),
      config.select_site_coord(part_index, site_index, 1),
      config.select_site_coord(part_index, site_index, 2)};
    if (has_old && coord[0] == px_[part_index] &&
        coord[1] == py_[part_index] && coord[2] == pz_[part_index]) {
      return;
    }
  } else if (!has_old) {
    return;
  }
  if (has_old) {
    if (!update_neighbors_(px_[part_index], py_[part_index], pz_[part_index],
                           part_index, -1., config)) {
      sums_ready_ = false;
      return;
    }
    has_[part_index] = 0;
  }
  if (site_index != -1) {
    if (part_index >= static_cast<int>(has_.size())) {
      has_.resize(part_index + 1, 0);
      px_.resize(part_index + 1);
      py_.resize(part_index + 1);
      pz_.resize(part_index + 1);
      sums_.resize(NUM_SUMS*(part_index + 1), 0.);
    }
    const double coord[3] = {
      config.select_site_coord(part_index, site_index, 0),
      config.select_site_coord(part_index, site_index, 1),
      config.select_site_coord(part_index, site_index, 2)};
    if (!update_neighbors_(coord[0], coord[1], coord[2], part_index, 1.,
                           config)) {
      sums_ready_ = false;
      return;
    }
    px_[part_index] = coord[0];
    py_[part_index] = coord[1];
    pz_[part_index] = coord[2];
    has_[part_index] = 1;
  }
  ++num_updates_;
  if (num_updates_ >= MAX_UPDATES) {
    rebuild_sums_(config, is_removed ? &select : NULL);
  }
}

bool VisitModelCellOptSW::compute_with_sums_(const int part1_index,
    const int site1_index,
    ModelThreeBody * model,
    const ModelParams& model_params,
    const Configuration& config) {
  const double xi = config.select_site_coord(part1_index, site1_index, 0);
  const double yi = config.select_site_coord(part1_index, site1_index, 1);
  const double zi = config.select_site_coord(part1_index, site1_index, 2);
  if (!neighbors_(xi, yi, zi, part1_index, config)) {
    sums_ready_ = false;
    return false;
  }
  const int type = sums_type_;
  const int num_neigh = static_cast<int>(npart_.size());
  ModelTwoBody * two_body = model->get_two_body();
  double energy_two_body = 0.;
  for (int j = 0; j < num_neigh; ++j) {
    energy_two_body += two_body->energy(nr2_[j], type, type, model_params);
  }

  // three-body with the selected site as the central site.
  const double cos_theta = sw_->cos_sw_theta();
  double three_body = 0.;
  for (int j = 0; j < num_neigh - 1; ++j) {
    double sum = 0.;
    for (int k = j + 1; k < num_neigh; ++k) {
      const double dcos = nux_[j]*nux_[k] + nuy_[j]*nuy_[k] + nuz_[j]*nuz_[k]
                        - cos_theta;
      sum += nrad_[k]*dcos*dcos;
    }
    three_body += nrad_[j]*sum;
  }

  // Three-body with each neighbor, j, as the central site, from the sums of
  // j without the term of the selected site at its stored position.
  const bool has_old = part1_index < static_cast<int>(has_.size()) &&
                       has_[part1_index];
  const bool is_at_old = has_old && xi == px_[part1_index] &&
                         yi == py_[part1_index] && zi == pz_[part1_index];
  const Box box(config.domain());
  const bool tilted = config.domain().is_tilted();
  const double cutoff_squared = sums_cutoff_*sums_cutoff_;
  for (int j = 0; j < num_neigh; ++j) {
    const int jpart = npart_[j];
    const double * sums = &sums_[NUM_SUMS*jpart];
    // the unit vector from j to i is the opposite of from i to j.
    const double ux = -nux_[j], uy = -nuy_[j], uz = -nuz_[j];
    double old[NUM_SUMS] = {0., 0., 0., 0., 0., 0., 0., 0., 0., 0.};
    if (is_at_old) {
      add_term(nrad_[j], ux, uy, uz, old);
    } else if (has_old) {
      double dx = px_[jpart] - px_[part1_index];
      double dy = py_[jpart] - py_[part1_index];
      double dz = pz_[jpart] - pz_[part1_index];
      min_image(box, tilted, &dx, &dy, &dz);
      const double r2 = dx*dx + dy*dy + dz*dz;
      if (r2 <= cutoff_squared && r2 > 0.) {
        const double distance = std::sqrt(r2);
        const double inv_distance = 1./distance;
        add_term(sw_->radial3body(distance, type, type, model_params),
                 -dx*inv_distance, -dy*inv_distance, -dz*inv_distance, old);
      }
    }
    const double s = sums[0] - old[0];
    const double udotv = ux*(sums[1] - old[1]) + uy*(sums[2] - old[2]) +
                         uz*(sums[3] - old[3]);
    const double uqu = ux*ux*(sums[4] - old[4]) + uy*uy*(sums[5] - old[5]) +
                       uz*uz*(sums[6] - old[6]) +
                       2.*(ux*uy*(sums[7] - old[7]) +
                           ux*uz*(sums[8] - old[8]) +
                           uy*uz*(sums[9] - old[9]));
    three_body += nrad_[j]*(uqu - 2.*cos_theta*udotv + cos_theta*cos_theta*s);
  }
  const double epsilon =
    model_params.select(epsilon_index()).mixed_values()[type][type];
  set_energy(energy_two_body + sw_->sw_lambda()*epsilon*three_body);
  return true;
}

void VisitModelCellOptSW::precompute(Configuration * config,
                                     ModelParams * params) {
  state_ready_ = false;
  sums_ready_ = false;
  sums_unsupported_ = false;
  VisitModelCell::precompute(config, params);
  // The model may have changed (e.g., its parameters were computed again).
  sw_ = NULL;
  sw_params_ = NULL;
  repair_(config);
}

void VisitModelCellOptSW::snapshot_(const Configuration& config,
    const int part_index, std::vector<double> * data) const {
  data->clear();
  if (config.is_ghost(part_index)) {
    data->push_back(0.);
    return;
  }
  const Particle& part = config.select_particle(part_index);
  const Group& group = config.group_select(this->cells().group()).group();
  if (!group.is_in(part, part_index)) {
    data->push_back(0.);
    return;
  }
  data->push_back(1.);
  for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
    if (group.is_site_type_in(config.select_site_type(part_index, site_index))) {
      const std::vector<double> coord =
        config.select_site_position(part_index, site_index).coord();
      data->insert(data->end(), coord.begin(), coord.end());
      data->push_back(static_cast<double>(config.select_site_type(part_index, site_index)));
      data->push_back(
        config.select_site_is_physical(part_index, site_index) ? 1. : 0.);
    }
  }
}

bool VisitModelCellOptSW::is_as_recorded_(const Configuration& config,
    const int part_index, const std::vector<double>& recorded) const {
  // The same as comparing snapshot_ with the recorded state, without making
  // the snapshot.
  const int size = static_cast<int>(recorded.size());
  const bool is_absent = (size == 1 && recorded[0] == 0.);
  if (config.is_ghost(part_index)) {
    return is_absent;
  }
  const Particle& part = config.select_particle(part_index);
  const Group& group = config.group_select(this->cells().group()).group();
  if (!group.is_in(part, part_index)) {
    return is_absent;
  }
  if (size < 1 || recorded[0] != 1.) {
    return false;
  }
  int index = 1;
  for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
    if (group.is_site_type_in(config.select_site_type(part_index, site_index))) {
      const int num_coord = config.dimension();
      double coord[3] = {0., 0., 0.};
      for (int dim = 0; dim < num_coord; ++dim) {
        coord[dim] = config.select_site_coord(part_index, site_index, dim);
      }
      if (index + num_coord + 2 > size) {
        return false;
      }
      for (int dim = 0; dim < num_coord; ++dim) {
        if (coord[dim] != recorded[index + dim]) {
          return false;
        }
      }
      index += num_coord;
      if (static_cast<double>(config.select_site_type(part_index, site_index)) != recorded[index] ||
          (config.select_site_is_physical(part_index, site_index) ? 1. : 0.)
            != recorded[index + 1]) {
        return false;
      }
      index += 2;
    }
  }
  return index == size;
}

void VisitModelCellOptSW::record_(const Configuration& config,
                                  const int part_index) {
  const int num_parts = static_cast<int>(config.particle_revisions().size());
  if (static_cast<int>(state_.size()) < num_parts) {
    state_.resize(num_parts, std::vector<double>(1, 0.));
    state_revisions_.resize(num_parts, 0);
  }
  snapshot_(config, part_index, &state_[part_index]);
  state_revisions_[part_index] = config.particle_revision(part_index);
}

void VisitModelCellOptSW::record_all_(const Configuration& config) {
  const int num_parts = static_cast<int>(config.particle_revisions().size());
  state_.resize(num_parts);
  state_revisions_.resize(num_parts);
  for (int part_index = 0; part_index < num_parts; ++part_index) {
    record_(config, part_index);
  }
  state_revision_ = config.revision();
  state_box_ = box_fingerprint(config.domain());
  state_ready_ = true;
}

bool VisitModelCellOptSW::matches_(const Configuration& config,
    const std::vector<int>& exclude, std::vector<int> * matched,
    bool * is_excluded_changed) const {
  matched->clear();
  *is_excluded_changed = false;
  if (!state_ready_ || box_fingerprint(config.domain()) != state_box_) {
    return false;
  }
  if (config.revision() == state_revision_) {
    return true;
  }
  const std::vector<uint64_t>& revisions = config.particle_revisions();
  const int num_parts = static_cast<int>(revisions.size());
  const int num_recorded = static_cast<int>(state_.size());
  std::vector<int> * candidates = &candidates_;
  if (!config.particles_changed_since(state_revision_, candidates)) {
    candidates->clear();
    for (int part_index = 0; part_index < num_parts; ++part_index) {
      if (part_index >= num_recorded ||
          revisions[part_index] != state_revisions_[part_index]) {
        candidates->push_back(part_index);
      }
    }
  }
  // A particle that was not recorded is not in the cells.
  static const std::vector<double> absent(1, 0.);
  int previous = -1;
  for (const int part_index : *candidates) {
    // A particle may be listed more than once, often consecutively.
    if (part_index == previous) {
      continue;
    }
    previous = part_index;
    const bool is_recorded = part_index < num_recorded;
    if (is_recorded && revisions[part_index] == state_revisions_[part_index]) {
      continue;
    }
    if (find_in_list(part_index, *matched)) {
      continue;
    }
    // Excluded particles (e.g., the selection of a trial) are also compared,
    // because they are often as recorded (e.g., their physical status was
    // changed and changed back before their old energy is computed), so that
    // the recorded revision of the Configuration can advance.
    if (is_as_recorded_(config, part_index,
                        is_recorded ? state_[part_index] : absent)) {
      matched->push_back(part_index);
    } else if (find_in_list(part_index, exclude)) {
      *is_excluded_changed = true;
    } else {
      return false;
    }
  }
  return true;
}

bool VisitModelCellOptSW::is_consistent_(const Configuration& config,
    const std::vector<int>& exclude) {
  bool is_excluded_changed;
  if (!matches_(config, exclude, &matched_, &is_excluded_changed)) {
    return false;
  }
  // The matched particles are as recorded, so only their revisions change.
  const std::vector<uint64_t>& revisions = config.particle_revisions();
  for (const int part_index : matched_) {
    if (part_index < static_cast<int>(state_.size())) {
      state_revisions_[part_index] = revisions[part_index];
    } else {
      record_(config, part_index);
    }
  }
  if (!is_excluded_changed) {
    state_revision_ = config.revision();
  }
  return true;
}

void VisitModelCellOptSW::repair_(Configuration * config) {
  DEBUG("repairing the cells and sums");
  // VisitModelCell::change_volume makes the cells again from the
  // Configuration, for any Domain.
  VisitModelCell::change_volume(0., -1, config);
  record_all_(*config);
  sums_ready_ = false;
  if (central_sums_ && !sums_unsupported_ && config->dimension() == 3 &&
      !get_inner_()->is_energy_map()) {
    rebuild_sums_(*config, NULL);
  }
}

void VisitModelCellOptSW::ensure_consistent_(Configuration * config,
    const std::vector<int>& exclude) {
  if (!is_consistent_(*config, exclude)) {
    repair_(config);
  }
}

void VisitModelCellOptSW::compute(
    ModelThreeBody * model,
    const ModelParams& model_params,
    Configuration * config,
    const int group_index) {
  // remember the model for when the sums are computed in finalize.
  if (central_sums_ && model->class_name() == "StillingerWeber") {
    remember_model_(dynamic_cast<const StillingerWeber *>(model),
                    model_params);
  }
  ensure_consistent_(config, std::vector<int>());
  VisitModelCell::compute(model, model_params, config, group_index);
}

void VisitModelCellOptSW::finalize(const Select& select,
                                   Configuration * config) {
  // The particles that are not selected must be as recorded. Otherwise, the
  // cells and sums are made again.
  const bool is_consistent = is_consistent_(*config,
                                            select.particle_indices());
  VisitModelCell::finalize(select, config);
  if (!is_consistent) {
    repair_(config);
    return;
  }
  // A removed particle is not in the cells (it may be removed from the
  // Configuration before or after finalize).
  for (const int part_index : select.particle_indices()) {
    record_(*config, part_index);
    if (select.trial_state() == 2) {
      state_[part_index].assign(1, 0.);
    }
  }
  state_revision_ = config->revision();
  if (!central_sums_ || sums_unsupported_ || config->dimension() != 3 ||
      get_inner_()->is_energy_map()) {
    return;
  }
  // The Configuration and cells are those of the accepted trial, except
  // that removed particles are still in the Configuration.
  if (!sums_ready_ || select.num_particles() != 1) {
    rebuild_sums_(*config, (select.trial_state() == 2) ? &select : NULL);
  } else {
    update_sums_(select, *config);
  }
}

void VisitModelCellOptSW::change_volume(const double delta_volume,
    const int dimension, Configuration * config) {
  VisitModelCell::change_volume(delta_volume, dimension, config);
  record_all_(*config);
  sums_ready_ = false;
}

void VisitModelCellOptSW::synchronize_(const VisitModel& visit,
                                       const Select& perturbed) {
  VisitModelCell::synchronize_(visit, perturbed);
  // The cells were not updated for the synchronized Configuration, so they
  // are made again before they are used.
  state_ready_ = false;
  sums_ready_ = false;
}

void VisitModelCellOptSW::check(const Configuration& config) const {
  // The cells and sums are compared only if they are consistent with the
  // Configuration. Otherwise, they are made again before they are used.
  std::vector<int> matched;
  bool is_excluded_changed;
  if (!matches_(config, std::vector<int>(), &matched, &is_excluded_changed)) {
    VisitModel::check(config);
    return;
  }
  VisitModelCell::check(config);
  if (!sums_ready_) {
    return;
  }
  // The stored positions are those of the Configuration.
  const Select& group = config.group_select(this->cells().group());
  std::vector<int> parts;
  for (int select_index = 0;
       select_index < group.num_particles();
       ++select_index) {
    const int part_index = group.particle_index(select_index);
    ASSERT(part_index < static_cast<int>(has_.size()) && has_[part_index] &&
           static_cast<int>(group.site_indices(select_index).size()) == 1,
      "particle: " << part_index << " does not have stored sums.");
    const std::vector<double> coord = config.select_site_position(part_index,
      group.site_indices(select_index)[0]).coord();
    ASSERT(coord[0] == px_[part_index] && coord[1] == py_[part_index] &&
           coord[2] == pz_[part_index],
      "The stored position: " << MAX_PRECISION << px_[part_index] << "," <<
      py_[part_index] << "," << pz_[part_index] << " of particle: " <<
      part_index << " is not the same as in the Configuration: " <<
      coord[0] << "," << coord[1] << "," << coord[2]);
    parts.push_back(part_index);
  }
  int num_stored = 0;
  for (const char has : has_) {
    if (has) {
      ++num_stored;
    }
  }
  ASSERT(num_stored == static_cast<int>(parts.size()), "There are stored " <<
    "sums for: " << num_stored << " particles but there are: " <<
    parts.size() << " in the Configuration.");

  // The stored sums are those computed from all pairs, without the cells.
  if (sums_type_ == -1) {
    return;
  }
  const Box box(config.domain());
  const bool tilted = config.domain().is_tilted();
  const double cutoff_squared = sums_cutoff_*sums_cutoff_;
  std::vector<double> expected(sums_.size(), 0.);
  const int num = static_cast<int>(parts.size());
  for (int index1 = 0; index1 < num - 1; ++index1) {
    const int part1 = parts[index1];
    for (int index2 = index1 + 1; index2 < num; ++index2) {
      const int part2 = parts[index2];
      double dx = px_[part2] - px_[part1];
      double dy = py_[part2] - py_[part1];
      double dz = pz_[part2] - pz_[part1];
      min_image(box, tilted, &dx, &dy, &dz);
      const double r2 = dx*dx + dy*dy + dz*dz;
      if (r2 <= cutoff_squared && r2 > 0.) {
        const double distance = std::sqrt(r2);
        const double g = sw_->radial3body(distance, sums_type_, sums_type_,
                                          *sw_params_);
        const double ux = dx/distance, uy = dy/distance, uz = dz/distance;
        add_term(g, ux, uy, uz, &expected[NUM_SUMS*part1]);
        add_term(g, -ux, -uy, -uz, &expected[NUM_SUMS*part2]);
      }
    }
  }
  for (const int part_index : parts) {
    for (int index = 0; index < NUM_SUMS; ++index) {
      const double stored = sums_[NUM_SUMS*part_index + index];
      const double expect = expected[NUM_SUMS*part_index + index];
      ASSERT(std::abs(stored - expect) <= 1e-8*(1. + std::abs(expect)),
        "The stored sum: " << index << " of particle: " << part_index <<
        " is: " << MAX_PRECISION << stored << " but is: " << expect <<
        " when computed from the Configuration.");
    }
  }
}

VisitModelCellOptSW::VisitModelCellOptSW(std::istream& istr)
  : VisitModelCell(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 7894, "unrecognized version: " << version);
  feasst_deserialize(&central_sums_, istr);
}

void VisitModelCellOptSW::serialize(std::ostream& ostr) const {
  VisitModelCell::serialize(ostr);
  feasst_serialize_version(7894, ostr);
  feasst_serialize(central_sums_, ostr);
}

}  // namespace feasst
