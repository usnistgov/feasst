
#ifndef FEASST_SYSTEM_ENERGY_MAP_H_
#define FEASST_SYSTEM_ENERGY_MAP_H_

#include <map>
#include <memory>
#include <string>

namespace feasst {

class Configuration;
class NeighborCriteria;
class Position;
class Select;

typedef std::map<std::string, std::string> argtype;

/**
  Define a generic interface for derived classes to store the interactions
  between pairs of sites in different particles.

  Derived classes contain the interactions of the last accepted configuration,
  and the new interactions of the current trial.
  The latter replace the former upon finalize, or are discarded upon revert.

  An EnergyMap cannot be in a reference potential, which is not computed by
  every trial.
 */
class EnergyMap {
 public:
  EnergyMap() {}

  /** @name Public Functions
   */
  //@{

  /// Add a new interaction of the current trial.
  /// If the same pair was already added, then it is replaced.
  virtual void update(
      const double energy,
      const int part1_index,
      const int site1_index,
      const int site1_type,
      const int part2_index,
      const int site2_index,
      const int site2_type,
      const double squared_distance,
      const Configuration& config) = 0;

  /// Return true if the energy of all interactions is stored (e.g., there are
  /// no criteria for inclusion).
  virtual bool is_queryable() const { return true; }

  /// Return the accepted interaction energy of a site.
  virtual double energy(const int part_index, const int site_index) const = 0;

  /// Return the total accepted energy.
  virtual double total_energy() const = 0;

  /// Discard the new interactions.
  virtual void revert(const Select& select) = 0;

  /// Replace the interactions of the selection with the new interactions.
  virtual void finalize(const Select& select) = 0;

  /**
    Add particles to the cluster that are neighbors of the given particle,
    and the neighbors of those neighbors, and so on.

    The positions of the cluster are unwrapped, so that a cluster that spans a
    periodic boundary is connected (e.g., in order to rotate it).
    The frame of reference is the sum of the periodic shifts from the first
    particle in the cluster to the given particle.

    The positions in config must be those of the accepted interactions. Thus,
    this cannot be used after a trial has perturbed the positions.
   */
  virtual void select_cluster(const NeighborCriteria& criteria,
                              const Configuration& config,
                              const int particle_node,
                              Select * cluster,
                              const Position& frame_of_reference) const = 0;

  /// Return true if the particles that neighbor each particle in the selection
  /// are different in the new and accepted interactions.
  /// This is useful for detailed balance with rigid cluster moves.
  virtual bool is_cluster_changed(const NeighborCriteria& criteria,
    const Select& select,
    const Configuration& config) const = 0;

  /// Obtain the neighbors of the target site that have the given site index.
  virtual void neighbors(
    const NeighborCriteria& criteria,
    const Configuration& config,
    const int target_particle,
    const int target_site,
    const int given_site_index,
    /// Return of the neighbors
    Select * neighbors,
    /// If true, use only the new interactions of the current trial.
    const bool is_new = false) const = 0;

  /// Check internal consistency.
  virtual void check(const Configuration& config) const = 0;

  /// Throw an exception if the accepted interactions are not the same.
  virtual void is_equal(const EnergyMap& map) const = 0;

  // Synchronize with another object of the same type.
  // Typically used with prefetch.
  virtual void synchronize_(const EnergyMap& map, const Select& perturbed) = 0;

  // serialization
  std::string class_name() const { return class_name_; }
  virtual void serialize(std::ostream& ostr) const = 0;
  explicit EnergyMap(std::istream& istr);
  virtual std::shared_ptr<EnergyMap> create(std::istream& istr) const = 0;
  virtual std::shared_ptr<EnergyMap> create(argtype * args) const = 0;
  static std::map<std::string, std::shared_ptr<EnergyMap> >& deserialize_map();
  static std::shared_ptr<EnergyMap> deserialize(std::istream& istr);
  static std::shared_ptr<EnergyMap> factory(const std::string name,
                                            argtype * args);
  virtual ~EnergyMap() {}

  //@}
 protected:
  std::string class_name_ = "EnergyMap";
  void serialize_energy_map_(std::ostream& ostr) const;
};

}  // namespace feasst

#endif  // FEASST_SYSTEM_ENERGY_MAP_H_
