
#ifndef FEASST_CONFIGURATION_PARTICLE_H_
#define FEASST_CONFIGURATION_PARTICLE_H_

#include <vector>
#include <string>
#include "utils/include/utils.h"
#include "configuration/include/properties.h"
#include "configuration/include/bond.h"

namespace feasst {

/**
  Particles may be a collection of sites (anisotropic) or a single site
  (isotropic).

  The positions of the sites are not stored in the Particle, but in the
  ParticleFactory (or Select) which contains it.
  The site types, physical flags, names and properties (and other per-site
  data) are also stored only in the ParticleFactory.
  The position of the first site is often used as the "center" of the
  particle with respect to whole-particle operations such as the following:

  1. distance-based particle cut-off methods
  2. wrapping positions about periodic boundary conditions
  3. rigid rotation of the particle
 */
class Particle : public PropertiedEntity {
 public:
  Particle() : PropertiedEntity() {}

  /// Obtain the type.
  int type() const { return type_; }

  /// Set the type.
  void set_type(const int type) { type_ = type; }

  /** @name Sites
    Sites of the particle. */
  //@{

  /// Add a site to the Particle.
  void add_site() { ++num_sites_; }

  /// Return the number of sites.
  int num_sites() const { return num_sites_; }

  /// Remove a particular site by its index.
  void remove_site(const int index);

  //@}
  /** @name Typing
    Site types and checks
   */
  //@{

  /// Return true if the particle is isotropic (e.g., 1 or less sites)
  bool is_isotropic();

  /// Check the properties.
  void check();

  /// Remove sites and bonds which are of the same type as a previous one,
  /// given the type of each site (site types are stored in ParticleFactory).
  void remove_non_unique_types(const std::vector<int>& site_types);

  //@}
  /** @name Bonds
    Bonds between two sites in the particle
   */
  //@{

  /// Return the number of bonds.
  int num_bonds() const { return static_cast<int>(bonds_.size()); }

  /// Return the bond by index.
  const Bond& bond(const int index) const;

  /// Return the bonds.
  const std::vector<Bond>& bonds() const { return bonds_; }

  /// Add a bond.
  void add_bond(const Bond& bond);

  /// Add a property to a bond.
  void add_bond_property(const int bond, const std::string name,
    const double value) { bonds_[bond].add_property(name, value); }

  /// Add bond model.
  void add_bond_model(const int bond, const std::string model) {
    bonds_[bond].set_model(model); }

  /// Erase all bonds from particle.
  void erase_bonds();

  /// Find the bond between the given site indices.
  const Bond& bond(const int site_index1, const int site_index2) const;

  /// List the site indices bonded to the given site.
  const std::vector<int>& bond_neighbors(const int site) const;

  //@}
  /** @name Angles
    Angles between three sites in the particle
   */
  //@{

  /// Return the number of angles.
  int num_angles() const { return static_cast<int>(angles_.size()); }

  /// Return the angle by index.
  const Angle& angle(const int index) const;

  /// Return the angles.
  const std::vector<Angle>& angles() const { return angles_; }

  /// Add an angle.
  void add_angle(const Angle& angle);

  /// Add a property to a bond.
  void add_angle_property(const int angle, const std::string name,
    const double value) { angles_[angle].add_property(name, value); }

  /// Add angle model.
  void add_angle_model(const int angle, const std::string model) {
    angles_[angle].set_model(model); }

  /// Find the angle between given sites 1-2-3, with 2 as the vertex.
  const Angle& angle(const int site_index1, const int site_index2,
                     const int site_index3) const;

  /// List the site indices that form angles with the given site.
  const std::vector<std::vector<int> >& angle_neighbors(const int site) const;

  //@}
  /** @name Dihedrals
    Dihedrals between four sites in the particle
   */
  //@{

  /// Return the number of dihedrals.
  int num_dihedrals() const { return static_cast<int>(dihedrals_.size()); }

  /// Return the dihedral by index.
  const Dihedral& dihedral(const int index) const;

  /// Return the dihedrals.
  const std::vector<Dihedral>& dihedrals() const { return dihedrals_; }

  /// Add a dihedral.
  void add_dihedral(const Dihedral& dihedral);

  /// Add a property to a bond.
  void add_dihedral_property(const int dihedral, const std::string name,
    const double value) { dihedrals_[dihedral].add_property(name, value); }

  /// Add dihedral model.
  void add_dihedral_model(const int dihedral, const std::string model) {
    dihedrals_[dihedral].set_model(model); }

  /// Find the dihedral between given sites 1-2-3-4.
  const Dihedral& dihedral(const int site_index1, const int site_index2,
                           const int site_index3, const int site_index4) const;

  /// List the site indices that form dihedrals with the given site.
  const std::vector<std::vector<int> >& dihedral_neighbors(
    const int site) const;

//  //@}
//  /** @name Impropers
//    Impropers between four sites in the particle
//   */
//  //@{
//
//  /// Return the number of impropers.
//  int num_impropers() const { return static_cast<int>(impropers_.size()); }
//
//  /// Return the improper by index.
//  const Improper& improper(const int index) const {
//    return impropers_[index]; }
//
//  /// Return the impropers.
//  const std::vector<Improper> impropers() const { return impropers_; }
//
//  /// Add an improper.
//  void add_improper(const Improper& improper) {
//    impropers_.push_back(improper); }
//
//  /// Set an improper.
//  void set_improper(const int index, const Improper& improper) {
//    impropers_[index] = improper; }

//  ~Particle() { check(); }

  //@}
  /** @name Other
    Other utility functions for particles
   */
  //@{

  /// Clear the names of the bonds, angles and dihedrals.
  void clear_names();

  Bond * get_bond(const int index);
  Angle * get_angle(const int index);
  Dihedral * get_dihedral(const int index);

  void serialize(std::ostream& ostr) const;
  explicit Particle(std::istream& istr);

 private:
  int type_ = 0;
  int num_sites_ = 0;
  std::vector<Bond> bonds_;
  std::vector<Angle> angles_;
  std::vector<Dihedral> dihedrals_;
//  std::vector<Improper> impropers_;

  // the first dimension is the site index, the second is:
  // bond index
  std::vector<std::vector<int> > bond_list_;
  // the index of the other site
  std::vector<std::vector<int> > bond_neighbors_;
  // angle index
  std::vector<std::vector<int> > angle_list_;
  std::vector<std::vector<std::vector<int> > > angle_neighbors_;
  // dihedral index
  std::vector<std::vector<int> > dihedral_list_;
  std::vector<std::vector<std::vector<int> > > dihedral_neighbors_;

  // temporary and not serialized
  std::vector<int> empty_;
  std::vector<std::vector<int> > empty2d_;

  void add_bond_(const Bond& bond, const int index,
    std::vector<std::vector<int> > * list);
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_PARTICLE_H_
