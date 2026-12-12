#include <algorithm>
#include <cmath>
#include <typeinfo>
#include <vector>
#include "utils/include/compiler.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "configuration/include/particle_factory.h"
#include "system/include/model_two_body.h"
#include "system/include/visit_model_inner.h"
#include "system/src/visit_all_sites.h"

namespace feasst {

namespace {

// The squared distances are computed for this many sites at a time.
constexpr int BLOCK = 256;

// Memory that is kept for the next call.
struct Work {
  // Squared distances of the pairs that interact, for each type of site.
  std::vector<std::vector<double> > squared_distances;
  // The indices of the second sites of the above pairs in SiteArrays, which are
  // only used if there is an EnergyMap.
  std::vector<std::vector<int> > indices;
  std::vector<double> energies;
  // Squared distances between the first site and all sites.
  std::vector<double> first_squared_distances;
};

Work * get_work(const int num_types) {
  static thread_local Work work;
  if (static_cast<int>(work.squared_distances.size()) < num_types) {
    work.squared_distances.resize(num_types);
    work.indices.resize(num_types);
  }
  // These are only not empty if an exception was caught during the last call.
  for (std::vector<double>& r2 : work.squared_distances) r2.clear();
  for (std::vector<int>& indices : work.indices) indices.clear();
  return &work;
}

// Add the energies of the squared distances in work, and then clear them.
// If is_mapped, also add the interactions with the first site to the EnergyMap.
void add_energies(const int index1, const int num_types,
    const Configuration& config, const ModelParams& model_params,
    ModelTwoBody * model, const bool is_mapped, VisitModelInner * inner,
    Work * work) {
  const SiteArrays& sites = config.particles().site_arrays();
  const int type1 = sites.type[index1];
  for (int type2 = 0; type2 < num_types; ++type2) {
    std::vector<double>& r2 = work->squared_distances[type2];
    const int num = static_cast<int>(r2.size());
    if (num == 0) continue;
    if (static_cast<int>(work->energies.size()) < num) {
      work->energies.resize(num);
    }
    double * energies = work->energies.data();
    model->energies(r2.data(), num, type1, type2, model_params, energies);
    double sum = 0.;
    for (int i = 0; i < num; ++i) {
      sum += energies[i];
    }
    inner->add_energy_(sum);
    if (is_mapped) {
      const int part1 = sites.particle[index1];
      const int site1 = index1 - sites.first_site[part1];
      std::vector<int>& indices = work->indices[type2];
      for (int i = 0; i < num; ++i) {
        const int part2 = sites.particle[indices[i]];
        inner->update_energy_map_(energies[i], part1, site1, type1, part2,
          indices[i] - sites.first_site[part2], type2, r2[i], config);
      }
      indices.clear();
    }
    r2.clear();
  }
}

// The inverse lengths are zero if the dimension is not periodic.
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

// The operations are in the same order as VisitPairs, except for the inverse
// lengths. These only change the number of wraps of a separation that is half
// of the domain, to within round-off, which is not within the cutoff.
FEASST_CLONES
void squared_distances_cuboid(const double * FEASST_RESTRICT x,
    const double * FEASST_RESTRICT y, const double * FEASST_RESTRICT z,
    const int num, const double x1, const double y1, const double z1,
    const Box& box, double * FEASST_RESTRICT r2) {
  const Box b = box;
  for (int i = 0; i < num; ++i) {
    double dx = x1 - x[i], dy = y1 - y[i], dz = z1 - z[i];
    dx -= b.lx*std::rint(dx*b.ilx);
    dy -= b.ly*std::rint(dy*b.ily);
    dz -= b.lz*std::rint(dz*b.ilz);
    r2[i] = dx*dx + dy*dy + dz*dz;
  }
}

FEASST_CLONES
void squared_distances_tilted(const double * FEASST_RESTRICT x,
    const double * FEASST_RESTRICT y, const double * FEASST_RESTRICT z,
    const int num, const double x1, const double y1, const double z1,
    const Box& box, double * FEASST_RESTRICT r2) {
  const Box b = box;
  for (int i = 0; i < num; ++i) {
    double dx = x1 - x[i], dy = y1 - y[i], dz = z1 - z[i];
    const double nz = std::rint(dz*b.ilz);
    dz -= nz*b.lz;
    dy -= nz*b.yz;
    dx -= nz*b.xz;
    const double ny = std::rint(dy*b.ily);
    dy -= ny*b.ly;
    dx -= ny*b.xy;
    dx -= b.lx*std::rint(dx*b.ilx);
    r2[i] = dz*dz + (dx*dx + dy*dy);
  }
}

// Select the indices of the squared distances within the cutoff, without
// branches, and return the number selected.
inline int select_within(const double cutoff_squared, const double * r2,
    const int num, int * selected) {
  int num_selected = 0;
  for (int i = 0; i < num; ++i) {
    selected[num_selected] = i;
    num_selected += (r2[i] <= cutoff_squared);
  }
  return num_selected;
}

inline double max_cutoff_squared(const std::vector<double>& cutoffs) {
  double max_squared = 0.;
  for (const double cutoff : cutoffs) {
    max_squared = std::max(max_squared, cutoff*cutoff);
  }
  return max_squared;
}

}  // namespace

bool use_visit_site_list(const VisitModelInner& inner,
    const Configuration& config) {
  return config.dimension() == 3 && typeid(inner) == typeid(VisitModelInner) &&
    inner.cutoff_index() >= 0;
}

bool use_visit_all_sites(const VisitModelInner& inner,
    const Configuration& config, const int group_index) {
  return group_index == 0 && use_visit_site_list(inner, config) &&
    config.particles().num() <= 4*config.num_particles();
}

VisitSiteList::VisitSiteList(VisitModelInner * inner,
    const Configuration& config, const ModelParams& model_params,
    ModelTwoBody * model, const bool is_old_config)
  : inner_(inner), config_(config), params_(model_params), model_(model),
    is_mapped_(inner->is_energy_map() && !is_old_config) {}

void VisitSiteList::compute(const int index1, const int * list,
    const int num_list) const {
  const SiteArrays& sites = config_.particles().site_arrays();
  if (!sites.is_physical[index1]) return;
  const int type1 = sites.type[index1];
  const int part1 = sites.particle[index1];
  const std::vector<double>& cutoffs =
    params_.select(inner_->cutoff_index()).mixed_values()[type1];
  const int num_types = static_cast<int>(cutoffs.size());
  const double max_squared = max_cutoff_squared(cutoffs);
  const Box box(config_.domain());
  const bool is_tilted = config_.domain().is_tilted();
  const double * all_x = sites.x.data();
  const double * all_y = sites.y.data();
  const double * all_z = sites.z.data();
  const double x1 = all_x[index1], y1 = all_y[index1], z1 = all_z[index1];
  Work * work = get_work(num_types);
  double x[BLOCK], y[BLOCK], z[BLOCK], r2[BLOCK];
  int selected[BLOCK];
  for (int first = 0; first < num_list; first += BLOCK) {
    const int num = std::min(BLOCK, num_list - first);
    for (int i = 0; i < num; ++i) {
      const int index2 = list[first + i];
      x[i] = all_x[index2];
      y[i] = all_y[index2];
      z[i] = all_z[index2];
    }
    if (is_tilted) {
      squared_distances_tilted(x, y, z, num, x1, y1, z1, box, r2);
    } else {
      squared_distances_cuboid(x, y, z, num, x1, y1, z1, box, r2);
    }
    const int num_selected = select_within(max_squared, r2, num, selected);
    for (int i = 0; i < num_selected; ++i) {
      const int index2 = list[first + selected[i]];
      if (sites.particle[index2] == part1 || !sites.is_physical[index2]) {
        continue;
      }
      const double squared_distance = r2[selected[i]];
      const int type2 = sites.type[index2];
      if (squared_distance <= cutoffs[type2]*cutoffs[type2]) {
        work->squared_distances[type2].push_back(squared_distance);
        if (is_mapped_) work->indices[type2].push_back(index2);
      }
    }
  }
  add_energies(index1, num_types, config_, params_, model_, is_mapped_, inner_,
               work);
}

VisitAllSites::VisitAllSites(VisitModelInner * inner,
    const Configuration& config, const ModelParams& model_params,
    ModelTwoBody * model, const bool is_old_config, const bool skip)
  : inner_(inner), config_(config), params_(model_params), model_(model),
    is_mapped_(inner->is_energy_map() && !is_old_config),
    skip_(skip && inner->cutoff_outer_index() != -1) {}

void VisitAllSites::compute(const int part1_index,
    const std::vector<int>& site1_indices, const int first_part2) {
  const SiteArrays& sites = config_.particles().site_arrays();
  if (first_part2 >= config_.particles().num()) return;
  const std::vector<std::vector<double> >& all_cutoffs =
    params_.select(inner_->cutoff_index()).mixed_values();
  const int num_types = static_cast<int>(all_cutoffs.size());
  const int num_sites = static_cast<int>(sites.x.size());
  const int first_index1 = sites.first_site[part1_index];
  const int first_index2 = sites.first_site[first_part2];
  const Box box(config_.domain());
  const bool is_tilted = config_.domain().is_tilted();
  const double * x = sites.x.data();
  const double * y = sites.y.data();
  const double * z = sites.z.data();
  Work * work = get_work(num_types);

  auto squared_distances = [&](const int index1, const int first,
                               const int num, double * r2) {
    (is_tilted ? squared_distances_tilted : squared_distances_cuboid)(
      x + first, y + first, z + first, num, x[index1], y[index1], z[index1],
      box, r2);
  };

  // The first sites are the first pair if they are selected.
  const bool skip = skip_ && !site1_indices.empty() && site1_indices[0] == 0 &&
    sites.is_physical[first_index1];
  const double * first_r2 = nullptr;
  if (skip) {
    work->first_squared_distances.resize(num_sites);
    squared_distances(first_index1, 0, num_sites,
                      work->first_squared_distances.data());
    first_r2 = work->first_squared_distances.data();
  }
  // Return true if the first sites are beyond the outer cutoff.
  auto is_skipped = [&](const int part2) {
    const int index2 = sites.first_site[part2];
    if (!sites.is_physical[index2]) return false;
    const int type1 = sites.type[first_index1], type2 = sites.type[index2];
    const double outer = params_.select(
      inner_->cutoff_outer_index()).mixed_values()[type1][type2];
    const double distance = all_cutoffs[type1][type2] + 2.*outer;
    return outer > 0 && first_r2[index2] > distance*distance;
  };

  const bool has_ghosts =
    config_.particles().num() != config_.num_particles();
  double block_r2[BLOCK];
  int selected[BLOCK];
  for (const int site1_index : site1_indices) {
    const int index1 = first_index1 + site1_index;
    if (!sites.is_physical[index1]) continue;
    const int type1 = sites.type[index1];
    const std::vector<double>& cutoffs = all_cutoffs[type1];
    const double max_squared = max_cutoff_squared(cutoffs);
    for (int first = first_index2; first < num_sites; first += BLOCK) {
      const int num = std::min(BLOCK, num_sites - first);
      const double * r2 = block_r2;
      if (skip && site1_index == 0) {
        r2 = first_r2 + first;
      } else {
        squared_distances(index1, first, num, block_r2);
      }
      const int num_selected = select_within(max_squared, r2, num, selected);
      for (int i = 0; i < num_selected; ++i) {
        const int index2 = first + selected[i];
        const double squared_distance = r2[selected[i]];
        const int type2 = sites.type[index2];
        const int part2 = sites.particle[index2];
        if (squared_distance <= cutoffs[type2]*cutoffs[type2] &&
            part2 != part1_index && sites.is_physical[index2] &&
            !(has_ghosts && config_.is_ghost(part2)) &&
            !(skip && is_skipped(part2))) {
          work->squared_distances[type2].push_back(squared_distance);
          if (is_mapped_) work->indices[type2].push_back(index2);
        }
      }
    }
    add_energies(index1, num_types, config_, params_, model_, is_mapped_,
                 inner_, work);
  }
}

}  // namespace feasst
