
#ifndef FEASST_CLUSTER_ENERGY_MAP_NEIGHBOR_H_
#define FEASST_CLUSTER_ENERGY_MAP_NEIGHBOR_H_

#include <map>
#include <memory>
#include <string>
#include <vector>
#include "system/include/energy_map.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/**
  For each site, store a list of the sites in other particles that interact
  (e.g., within the cutoff, even if the energy is zero).

  EnergyMapAll is a previous name that may still be used as an argument to
  create EnergyMapNeighbor.
 */
class EnergyMapNeighbor : public EnergyMap {
 public:
  explicit EnergyMapNeighbor(argtype args = argtype());
  explicit EnergyMapNeighbor(argtype * args);

  /** @name Public Functions
   */
  //@{

  void update(
      const double energy,
      const int part1_index,
      const int site1_index,
      const int site1_type,
      const int part2_index,
      const int site2_index,
      const int site2_type,
      const double squared_distance,
      const Configuration& config) override;
  double energy(const int part_index, const int site_index) const override;
  double total_energy() const override;
  void revert(const Select& select) override;
  void finalize(const Select& select) override;
  void select_cluster(const NeighborCriteria& criteria,
                      const Configuration& config,
                      const int particle_node,
                      Select * cluster,
                      const Position& frame_of_reference) const override;
  bool is_cluster_changed(const NeighborCriteria& criteria,
    const Select& select,
    const Configuration& config) const override;
  void neighbors(
    const NeighborCriteria& criteria,
    const Configuration& config,
    const int target_particle,
    const int target_site,
    const int given_site_index,
    Select * neighbors,
    const bool is_new = false) const override;
  void check(const Configuration& config) const override;
  void is_equal(const EnergyMap& map) const override;
  void synchronize_(const EnergyMap& map, const Select& perturbed) override;

  // serialization
  std::shared_ptr<EnergyMap> create(std::istream& istr) const override {
    return std::make_shared<EnergyMapNeighbor>(istr); }
  std::shared_ptr<EnergyMap> create(argtype * args) const override {
    return std::make_shared<EnergyMapNeighbor>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit EnergyMapNeighbor(std::istream& istr);
  virtual ~EnergyMapNeighbor() {}

  //@}
 protected:
  void serialize_energy_map_neighbor_(std::ostream& ostr) const;

  // Remove the pair if it was the last one added by update.
  void remove_last_new_pair_(const int part1, const int site1,
                             const int part2, const int site2);

 private:
  // The interaction of a site with the site of another particle.
  struct Neighbor {
    int part;
    int site;
    double energy;
    double squared_distance;
  };

  // The neighbors of one site, sorted by particle and then site.
  typedef std::vector<Neighbor> Neighbors;

  // The interaction of the first site with a neighbor.
  struct NewPair {
    int part;
    int site;
    Neighbor neighbor;
  };

  // The first index is the particle and the second is the site.
  // Each pair is stored twice, in the neighbors of both sites.
  std::vector<std::vector<Neighbors> > neighbors_;

  // The interactions of the current trial. Each pair is stored once, with the
  // sites in any order. If a pair was added more than once, use only the last.
  std::vector<NewPair> new_pairs_;

  // Return the neighbors of a site, which may be empty.
  const Neighbors& neighbors_of_(const int part, const int site) const;

  // Same as above, but for the new interactions.
  Neighbors new_neighbors_of_(const int part, const int site) const;

  // Return the first neighbor that is not before the given site.
  static Neighbors::const_iterator find_(const Neighbors& neighbors,
                                         const int part, const int site);

  // Add or replace a neighbor in the sorted list.
  static void insert_(const Neighbor& neighbor, Neighbors * neighbors);

  // Add or replace a pair in the neighbors of both sites.
  void insert_pair_(const int part, const int site, const Neighbor& neighbor);

  // Remove all neighbors of each site in the selection, and remove these sites
  // from the neighbors of all others.
  void remove_(const Select& select);

  bool is_accepted_(const NeighborCriteria& criteria,
                    const Configuration& config,
                    const int part, const int site,
                    const Neighbor& neighbor) const;
};

inline std::shared_ptr<EnergyMapNeighbor> MakeEnergyMapNeighbor(
    const argtype& args = argtype()) {
  return std::make_shared<EnergyMapNeighbor>(args);
}

}  // namespace feasst

#endif  // FEASST_CLUSTER_ENERGY_MAP_NEIGHBOR_H_
