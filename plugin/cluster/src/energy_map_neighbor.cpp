#include <algorithm>
#include <utility>
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/serialize.h"
#include "utils/include/utils.h"  // find_in_list
#include "math/include/position.h"
#include "math/include/utils_math.h"
#include "configuration/include/configuration.h"
#include "configuration/include/domain.h"
#include "configuration/include/neighbor_criteria.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/select.h"
#include "cluster/include/energy_map_neighbor.h"

namespace feasst {

FEASST_MAPPER(EnergyMapNeighbor,);
FEASST_MAPPER_ALIAS(EnergyMapNeighbor, EnergyMapAll);

EnergyMapNeighbor::EnergyMapNeighbor(argtype * args) : EnergyMap() {
  class_name_ = "EnergyMapNeighbor";
}
EnergyMapNeighbor::EnergyMapNeighbor(argtype args) : EnergyMapNeighbor(&args) {
  feasst_check_all_used(args);
}

void EnergyMapNeighbor::update(
    const double energy,
    const int part1_index,
    const int site1_index,
    const int site1_type,
    const int part2_index,
    const int site2_index,
    const int site2_type,
    const double squared_distance,
    const Configuration& config) {
  new_pairs_.push_back({part1_index, site1_index,
    {part2_index, site2_index, energy, squared_distance}});
}

void EnergyMapNeighbor::remove_last_new_pair_(const int part1, const int site1,
    const int part2, const int site2) {
  if (new_pairs_.empty()) return;
  const NewPair& last = new_pairs_.back();
  if (last.part == part1 && last.site == site1 &&
      last.neighbor.part == part2 && last.neighbor.site == site2) {
    new_pairs_.pop_back();
  }
}

const EnergyMapNeighbor::Neighbors& EnergyMapNeighbor::neighbors_of_(
    const int part, const int site) const {
  static const Neighbors empty;
  if (part >= static_cast<int>(neighbors_.size()) ||
      site >= static_cast<int>(neighbors_[part].size())) {
    return empty;
  }
  return neighbors_[part][site];
}

EnergyMapNeighbor::Neighbors EnergyMapNeighbor::new_neighbors_of_(
    const int part, const int site) const {
  Neighbors neighbors;
  for (const NewPair& pair : new_pairs_) {
    const Neighbor& neigh = pair.neighbor;
    if (pair.part == part && pair.site == site) {
      insert_(neigh, &neighbors);
    } else if (neigh.part == part && neigh.site == site) {
      insert_({pair.part, pair.site, neigh.energy, neigh.squared_distance},
              &neighbors);
    }
  }
  return neighbors;
}

EnergyMapNeighbor::Neighbors::const_iterator EnergyMapNeighbor::find_(
    const Neighbors& neighbors, const int part, const int site) {
  return std::lower_bound(neighbors.begin(), neighbors.end(),
    std::make_pair(part, site),
    [](const Neighbor& neigh, const std::pair<int, int>& value) {
      return neigh.part < value.first ||
             (neigh.part == value.first && neigh.site < value.second);
    });
}

void EnergyMapNeighbor::insert_(const Neighbor& neighbor,
    Neighbors * neighbors) {
  const auto found = find_(*neighbors, neighbor.part, neighbor.site);
  if (found != neighbors->end() && found->part == neighbor.part &&
      found->site == neighbor.site) {
    (*neighbors)[found - neighbors->begin()] = neighbor;
  } else {
    neighbors->insert(found, neighbor);
  }
}

void EnergyMapNeighbor::insert_pair_(const int part, const int site,
    const Neighbor& neighbor) {
  const int max_part = std::max(part, neighbor.part);
  if (max_part >= static_cast<int>(neighbors_.size())) {
    neighbors_.resize(max_part + 1);
  }
  auto neighbors_of = [this](const int part, const int site) {
    std::vector<Neighbors>& sites = neighbors_[part];
    if (site >= static_cast<int>(sites.size())) sites.resize(site + 1);
    return &sites[site];
  };
  insert_(neighbor, neighbors_of(part, site));
  insert_({part, site, neighbor.energy, neighbor.squared_distance},
          neighbors_of(neighbor.part, neighbor.site));
}

void EnergyMapNeighbor::remove_(const Select& select) {
  for (int index = 0; index < select.num_particles(); ++index) {
    const int part = select.particle_index(index);
    if (part >= static_cast<int>(neighbors_.size())) continue;
    for (const int site : select.site_indices(index)) {
      if (site >= static_cast<int>(neighbors_[part].size())) continue;
      Neighbors& neighbors = neighbors_[part][site];
      for (const Neighbor& neigh : neighbors) {
        Neighbors& inverse = neighbors_[neigh.part][neigh.site];
        const auto found = find_(inverse, part, site);
        ASSERT(found != inverse.end() && found->part == part &&
          found->site == site, "particle " << part << " site " << site
          << " is not a neighbor of its neighbor: particle " << neigh.part
          << " site " << neigh.site);
        inverse.erase(found);
      }
      neighbors.clear();
    }
  }
}

void EnergyMapNeighbor::revert(const Select& select) {
  new_pairs_.clear();
}

void EnergyMapNeighbor::finalize(const Select& select) {
  remove_(select);
  if (select.trial_state() != 2) {  // the selection was not removed
    for (const NewPair& pair : new_pairs_) {
      insert_pair_(pair.part, pair.site, pair.neighbor);
    }
  }
  new_pairs_.clear();
}

void EnergyMapNeighbor::synchronize_(const EnergyMap& map,
    const Select& perturbed) {
  const auto * other = dynamic_cast<const EnergyMapNeighbor *>(&map);
  ASSERT(other, "cannot synchronize with " << map.class_name());
  remove_(perturbed);
  for (int index = 0; index < perturbed.num_particles(); ++index) {
    const int part = perturbed.particle_index(index);
    for (const int site : perturbed.site_indices(index)) {
      for (const Neighbor& neigh : other->neighbors_of_(part, site)) {
        insert_pair_(part, site, neigh);
      }
    }
  }
  new_pairs_ = other->new_pairs_;
}

double EnergyMapNeighbor::energy(const int part_index,
    const int site_index) const {
  double energy = 0.;
  for (const Neighbor& neigh : neighbors_of_(part_index, site_index)) {
    energy += neigh.energy;
  }
  return energy;
}

double EnergyMapNeighbor::total_energy() const {
  double energy = 0.;
  for (const std::vector<Neighbors>& sites : neighbors_) {
    for (const Neighbors& neighbors : sites) {
      for (const Neighbor& neigh : neighbors) {
        energy += neigh.energy;
      }
    }
  }
  return 0.5*energy;  // each pair is stored twice
}

bool EnergyMapNeighbor::is_accepted_(const NeighborCriteria& criteria,
    const Configuration& config,
    const int part, const int site,
    const Neighbor& neighbor) const {
  return criteria.is_accepted(neighbor.energy, neighbor.squared_distance,
    config.select_site_type(part, site),
    config.select_site_type(neighbor.part, neighbor.site));
}

void EnergyMapNeighbor::select_cluster(
    const NeighborCriteria& criteria,
    const Configuration& config,
    const int particle_node,
    Select * cluster,
    const Position& frame_of_reference) const {
  if (particle_node >= static_cast<int>(neighbors_.size())) return;
  const std::vector<Neighbors>& sites = neighbors_[particle_node];
  for (int site = 0; site < static_cast<int>(sites.size()); ++site) {
    for (const Neighbor& neigh : sites[site]) {
      if (!is_accepted_(criteria, config, particle_node, site, neigh) ||
          find_in_list(neigh.part, cluster->particle_indices())) {
        continue;
      }
      // Shift the neighbor to the periodic image that is closest to the node.
      Position node_pos, neigh_pos;
      config.select_site_position(particle_node, site, &node_pos);
      config.select_site_position(neigh.part, neigh.site, &neigh_pos);
      Position relative(config.dimension()), pbc(config.dimension());
      double squared_distance;
      config.domain().wrap_opt(node_pos, neigh_pos, &relative, &pbc,
                               &squared_distance);
      Position frame = frame_of_reference;
      frame.subtract(pbc);
      cluster->add_particle(config.select_particle(neigh.part), neigh.part);
      cluster->load_positions_of_last(config.particles(), frame);
      select_cluster(criteria, config, neigh.part, cluster, frame);
    }
  }
}

bool EnergyMapNeighbor::is_cluster_changed(
    const NeighborCriteria& criteria,
    const Select& select,
    const Configuration& config) const {
  std::vector<int> accepted, updated;
  auto sort_unique = [](std::vector<int> * list) {
    std::sort(list->begin(), list->end());
    list->erase(std::unique(list->begin(), list->end()), list->end());
  };
  for (int index = 0; index < select.num_particles(); ++index) {
    const int part = select.particle_index(index);
    accepted.clear();
    updated.clear();
    for (const int site : select.site_indices(index)) {
      for (const Neighbor& neigh : neighbors_of_(part, site)) {
        if (is_accepted_(criteria, config, part, site, neigh)) {
          accepted.push_back(neigh.part);
        }
      }
      for (const Neighbor& neigh : new_neighbors_of_(part, site)) {
        if (is_accepted_(criteria, config, part, site, neigh)) {
          updated.push_back(neigh.part);
        }
      }
    }
    sort_unique(&accepted);
    sort_unique(&updated);
    if (accepted != updated) return true;
  }
  return false;
}

void EnergyMapNeighbor::neighbors(
    const NeighborCriteria& criteria,
    const Configuration& config,
    const int target_particle,
    const int target_site,
    const int given_site_index,
    Select * neighbors,
    const bool is_new) const {
  neighbors->clear();
  auto add = [&](const Neighbors& list) {
    for (const Neighbor& neigh : list) {
      if (neigh.site == given_site_index &&
          is_accepted_(criteria, config, target_particle, target_site, neigh)) {
        neighbors->add_site(neigh.part, neigh.site);
      }
    }
  };
  if (is_new) {
    add(new_neighbors_of_(target_particle, target_site));
  } else {
    add(neighbors_of_(target_particle, target_site));
  }
}

void EnergyMapNeighbor::check(const Configuration& config) const {
  for (int part = 0; part < static_cast<int>(neighbors_.size()); ++part) {
    for (int site = 0; site < static_cast<int>(neighbors_[part].size());
         ++site) {
      const Neighbors& neighbors = neighbors_[part][site];
      if (neighbors.empty()) continue;
      ASSERT(site < config.select_particle(part).num_sites(), "particle "
        << part << " has no site " << site);
      for (const std::shared_ptr<Select>& ghost : config.ghosts()) {
        ASSERT(!find_in_list(part, ghost->particle_indices()), "particle "
          << part << " was removed but has neighbors.");
      }
      for (int index = 0; index < static_cast<int>(neighbors.size()); ++index) {
        const Neighbor& neigh = neighbors[index];
        if (index > 0) {
          const Neighbor& previous = neighbors[index - 1];
          ASSERT(previous.part < neigh.part || (previous.part == neigh.part &&
            previous.site < neigh.site), "neighbors are not sorted");
        }
        ASSERT(neigh.part != part, "particle " << part
          << " is its own neighbor");
        const Neighbors& inverse = neighbors_of_(neigh.part, neigh.site);
        const auto found = find_(inverse, part, site);
        ASSERT(found != inverse.end() && found->part == part &&
          found->site == site && found->energy == neigh.energy &&
          found->squared_distance == neigh.squared_distance,
          "particle " << part << " site " << site << " and particle "
          << neigh.part << " site " << neigh.site
          << " do not have the same interaction with each other");
      }
    }
  }
}

void EnergyMapNeighbor::is_equal(const EnergyMap& map) const {
  const auto * other = dynamic_cast<const EnergyMapNeighbor *>(&map);
  ASSERT(other, "cannot compare with " << map.class_name());
  const int num_part = std::max(neighbors_.size(), other->neighbors_.size());
  for (int part = 0; part < num_part; ++part) {
    int num_site = 0;
    for (const EnergyMapNeighbor * emap : {this, other}) {
      if (part < static_cast<int>(emap->neighbors_.size())) {
        num_site = std::max(num_site,
                            static_cast<int>(emap->neighbors_[part].size()));
      }
    }
    for (int site = 0; site < num_site; ++site) {
      const Neighbors& list1 = neighbors_of_(part, site);
      const Neighbors& list2 = other->neighbors_of_(part, site);
      ASSERT(list1.size() == list2.size(), "particle " << part << " site "
        << site << " has " << list1.size() << " neighbors != "
        << list2.size());
      for (int index = 0; index < static_cast<int>(list1.size()); ++index) {
        const Neighbor& neigh1 = list1[index];
        const Neighbor& neigh2 = list2[index];
        ASSERT(neigh1.part == neigh2.part && neigh1.site == neigh2.site,
          "particle " << part << " site " << site << " has neighbor particle "
          << neigh1.part << " site " << neigh1.site << " != particle "
          << neigh2.part << " site " << neigh2.site);
        ASSERT(is_equal_within_decimal_places(neigh1.energy, neigh2.energy, 6)
          && is_equal_within_decimal_places(neigh1.squared_distance,
                                            neigh2.squared_distance, 6),
          MAX_PRECISION << "particle " << part << " site " << site
          << " and particle " << neigh1.part << " site " << neigh1.site
          << " have energy " << neigh1.energy << " != " << neigh2.energy
          << " or squared distance " << neigh1.squared_distance << " != "
          << neigh2.squared_distance);
      }
    }
  }
}

void EnergyMapNeighbor::serialize_energy_map_neighbor_(
    std::ostream& ostr) const {
  serialize_energy_map_(ostr);
  feasst_serialize_version(2948, ostr);
  auto serialize_neighbor = [&ostr](const Neighbor& neigh) {
    feasst_serialize(neigh.part, ostr);
    feasst_serialize(neigh.site, ostr);
    feasst_serialize(neigh.energy, ostr);
    feasst_serialize(neigh.squared_distance, ostr);
  };
  feasst_serialize(neighbors_.size(), ostr);
  for (const std::vector<Neighbors>& sites : neighbors_) {
    feasst_serialize(sites.size(), ostr);
    for (const Neighbors& neighbors : sites) {
      feasst_serialize(neighbors.size(), ostr);
      for (const Neighbor& neigh : neighbors) serialize_neighbor(neigh);
    }
  }
  feasst_serialize(new_pairs_.size(), ostr);
  for (const NewPair& pair : new_pairs_) {
    feasst_serialize(pair.part, ostr);
    feasst_serialize(pair.site, ostr);
    serialize_neighbor(pair.neighbor);
  }
}

void EnergyMapNeighbor::serialize(std::ostream& ostr) const {
  serialize_energy_map_neighbor_(ostr);
}

EnergyMapNeighbor::EnergyMapNeighbor(std::istream& istr) : EnergyMap(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 2948, "mismatch:" << version);
  auto deserialize_size = [&istr]() {
    int size;
    feasst_deserialize(&size, istr);
    return size;
  };
  auto deserialize_neighbor = [&istr](Neighbor * neigh) {
    feasst_deserialize(&neigh->part, istr);
    feasst_deserialize(&neigh->site, istr);
    feasst_deserialize(&neigh->energy, istr);
    feasst_deserialize(&neigh->squared_distance, istr);
  };
  neighbors_.resize(deserialize_size());
  for (std::vector<Neighbors>& sites : neighbors_) {
    sites.resize(deserialize_size());
    for (Neighbors& neighbors : sites) {
      neighbors.resize(deserialize_size());
      for (Neighbor& neigh : neighbors) deserialize_neighbor(&neigh);
    }
  }
  new_pairs_.resize(deserialize_size());
  for (NewPair& pair : new_pairs_) {
    feasst_deserialize(&pair.part, istr);
    feasst_deserialize(&pair.site, istr);
    deserialize_neighbor(&pair.neighbor);
  }
}

}  // namespace feasst
