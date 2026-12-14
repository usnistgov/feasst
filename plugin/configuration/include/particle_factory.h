
#ifndef FEASST_CONFIGURATION_PARTICLE_FACTORY_H_
#define FEASST_CONFIGURATION_PARTICLE_FACTORY_H_

#include <memory>
#include <string>
#include <vector>
#include "utils/include/utils.h"
#include "math/include/position.h"
#include "math/include/euler.h"
#include "configuration/include/particle.h"

namespace feasst {

class Group;
class ModelParam;
class ModelParams;
class PhysicalConstants;

/*
  The positions, types, physical flags, names, orientations (Euler angles phi,
  theta and psi), anisotropic flags, cells and properties (the only copies) of
  all sites in contiguous arrays (structure of arrays), for optimized loops.
  The cell of a site in a cell list is cell[cell_list][site], or -1 if the site
  is not in that cell list. There is one array for each cell list that has been
  set.
  Site names are empty unless the factory has unique particles or types.
  The sites of a particle are contiguous, in order, and begin at
  first_site[particle_index], and particle is the index of the particle of each
  site.
  Ghost particles are included.
  Coordinates beyond the dimensions of the site are zero.
  These are only changed by ParticleFactory.
 */
struct SiteArrays {
  std::vector<double> x, y, z;
  std::vector<int> type, particle;
  std::vector<char> is_physical;
  std::vector<std::string> name;
  std::vector<double> phi, theta, psi;
  std::vector<char> is_anisotropic;
  std::vector<std::vector<int> > cell;
  std::vector<Properties> properties;
  std::vector<int> first_site;
};

/**
  A container for a list of particles.
  There are effectively three different uses:

    1. A list of particles that exist in a simulation. In this case there can
       be multiple particles and sites of the same type.

    2. A list of particle types that may exist in a simulation. In this case
       there cannot be multiple particles of the same type.
       This is enforced by ParticleFactory::unique_particles().

    3. A list of site and bond types (contained within particles) that may exist
       in a simulation.
       In this case, there cannot be multiple sites or bonds of the same type.
       Each particle contains only the site types that it added, so that the
       index of a site in the arrays is its site type.
       Bond, angle and dihedral types are local to the particle.
       This contains site-based and bond-based properties.
       This is enforced by ParticleFactory::unique_types().
 */
class ParticleFactory {
 public:
  ParticleFactory();

  /// Adjust the site types of added particles to ensure uniqueness.
  /// Returns self for chain setting.
  ParticleFactory& unique_particles();

  /**
    Only add sites or bonds which are new as a holder for site- or bond- type
    properties.
    Note that ParticleFactory::unique_particles() is also applied.
    Returns self for chain setting.
   */
  ParticleFactory& unique_types();

  /**
    Check that no site, particle, bond, angle or dihedral type is skipped.
    As particles and sites are added, a never before seen type must be only
    one higher than the previous maximum index.
    Types begin with 0.

    For example, a particle with sites of type {0, 2} is invalid because
    the second site of type "2" appears without a previous type "1" site.

    In another example, a particle with sites of type {1,2} is invalid because
    the site type doesn't begin with 0.

    Note: for partial configurations by groups, these checks may not apply.
   */
  void check_types(int * num_site_types, int * num_particle_types,
                   int * num_bond_types, int * num_angle_types,
                   int * num_dihedral_types) const;

  /// Check that no site, particle, bond, angle or dihedral type is skipped.
  void check_types() const;

  /// Check that no site type is skipped. Return number of site types.
  int check_site_types() const;

  /// Check that no particle type is skipped. Return number of particle types.
  int check_particle_types() const;

  /// Check that no bond type is skipped. Return number of bond types.
  int check_bond_types() const;

  /// Check that no angle type is skipped. Return number of angle types.
  int check_angle_types() const;

  /// Check that no dihedral type is skipped. Return number of dihedral types.
  int check_dihedral_types() const;

  /**
    Add a particle type by file, and return the site type of each site type in
    the file, in the order of the file.

    For unique_types, site types share one namespace: a site type with the
    name of an existing site type is that type, and must have the same
    properties.
    Numeric names that already exist are instead named [number]@name
    (deprecated, with a warning).
    New site types are appended.

    For unique_particles without unique_types, the site types are given by
    global_site_types, or are new if empty.
   */
  std::vector<int> add(const std::string file_name,
    /// Name of the particle type.
    const std::string name = "",
    /// If true, for unique_types, name the site types TYPE\@name and do not
    /// share them with other particle types.
    const bool distinct_site_types = false,
    const std::vector<int>& global_site_types = std::vector<int>());

  /// Add a particle with the given positions, types, names and properties of
  /// each site.
  /// All sites are physical, and a site is anisotropic if it has the
  /// property "anisotropic".
  void add(const Particle& particle, const std::vector<Position>& positions,
           const std::vector<int>& site_types,
           const std::vector<std::string>& site_names,
           const std::vector<Properties>& site_properties,
           const std::string name = "");

  /// Add a copy of a particle, and its positions, site types, physical
  /// and anisotropic flags, orientations, cells, site names and site
  /// properties, from another factory.
  void add(const ParticleFactory& particles, const int particle_index,
           const std::string name = "");

  /// Remove particle by index.
  void remove(const int particle_index);

  /// Return particle by index.
  const Particle& particle(const int particle_index) const {
    return particles_[particle_index];
  }

  /// Return particles.
  const std::vector<Particle>& particles() const { return particles_; }

  /// Return the number of particles.
  int num() const { return static_cast<int>(particles_.size()); }

  /// Replace positions of the particle by index with those of a particle
  /// in another factory.
  void replace_position(const int particle_index,
                        const ParticleFactory& particles,
                        const int replacement_index);

  /// Replace position of the site by index.
  void replace_position(const int particle_index,
                        const int site_index,
                        const Position& replacement);

  /// Replace properties of the site by index.
  void replace_properties(const int particle_index,
                          const int site_index,
                          const Properties& replacement);

  /// Scale particle positions by a constant factor in the given dimension.
  void scale_particle_positions(
    /// Scale in this dimension. If -1, scale in all dimensions.
    const int dimen,
    const double factor);

  /// Check consistency of dimensionality of positions of particles and sites.
  /// By default, for dimension == -1, determine automatically.
  void check(const int dimension = -1) const;

  /// Return the number of site types.
  int num_site_types() const { return check_site_types(); }

  /// Return the number of sites.
  int num_sites() const;

  /// Return the number of particle types.
  int num_particle_types() const { return check_particle_types(); }

  /// Return the number of bond types.
  int num_bond_types() const { return check_bond_types(); }

  /// Return the number of bonds.
  int num_bonds() const;

  /// Return the number of angle types.
  int num_angle_types() const { return check_angle_types(); }

  /// Return the number of angles.
  int num_angles() const;

  /// Return the number of dihedral types.
  int num_dihedral_types() const { return check_dihedral_types(); }

  /// Return the number of dihedrals.
  int num_dihedrals() const;

  /// Change the site type of a given site in a particle.
  void set_site_type(const int particle,
                     const int site,
                     const int site_type) {
    arrays_.type[arrays_.first_site[particle] + site] = site_type; }

  /// Remove particles and sites based on the group.
  void remove(const Group& group);

  /// Displace the particle with given index.
  void displace(const int particle_index, const Position& displacement);

  /// Return the model parameters.
  const ModelParams& model_params() const;

  // Return the ModelParams (developers only)
  ModelParams * get_model_params() { return model_params_.get(); }

  /// Add a custom type of model parameter.
  void add(const std::shared_ptr<ModelParam> param);

  /// Modify model parameter of a given site type and name to value.
  void set_model_param(const std::string name,
                       const int site_type,
                       const double value);

  /// Modify a mixed model parameter of given site types and name to value.
  void set_model_param(const std::string name,
                       const int site_type1,
                       const int site_type2,
                       const double value);

  /// Set mixed model parameters using a file.
  void set_model_param(const std::string name, const std::string filename,
    /// Optionally provide a list of names of site types
    std::vector<std::string> * site_type_names = NULL);

  /// Set mixed model parameters using a file (see Configuration).
  void set_model_param(const std::string filename,
    /// Optionally provide a list of names of site types
    std::vector<std::string> * site_type_names = NULL);

  /// Add model parameter of a given name to value.
  void add_model_param(const std::string name,
                       const double value);

  /// Add or set model parameter of a given name to value.
  void add_or_set_model_param(const std::string name,
                              const double value);

  /// Set the minimum cutoff to sigma.
  void set_cutoff_min_to_sigma();

  /// Set the physical constants in model parameters.
  void set_physical_constants(std::shared_ptr<PhysicalConstants> constants);

  /// Set site as physical/nonphysical.
  void set_site_physical(const int particle, const int site, const bool phys);

  /// Add particle property.
  void add_property(const std::string name,
      const double value,
      const int particle_index) {
    particles_[particle_index].add_property(name, value); }

  /// Add property to all particles.
  void add_property(const std::string name, const double value) {
    for (Particle& part : particles_) {
      part.add_property(name, value);
    }
  }

  /// Set particle property.
  void set_property(const std::string name,
      const double value,
      const int particle_index) {
    particles_[particle_index].set_property(name, value); }

  /// Add the property of sites in a particle.
  void add_site_property(const std::string name,
      const double value,
      const int particle_index,
      const int site_index) {
    get_site_properties_(particle_index, site_index)->add(name, value); }

  /// Add or set the property of sites in a particle.
  void add_or_set_site_property(const std::string name,
      const double value,
      const int particle_index,
      const int site_index) {
    get_site_properties_(particle_index, site_index)->add_or_set(name,
                                                                 value); }

  /// Set the property of sites in a particle.
  void set_site_property(const std::string name,
      const double value,
      const int particle_index,
      const int site_index) {
    get_site_properties_(particle_index, site_index)->set(name, value); }

  /// Set the property of sites in a particle by index instead of name.
  void set_site_property(const int index,
      const double value,
      const int particle_index,
      const int site_index) {
    get_site_properties_(particle_index, site_index)->set_value(index,
                                                                value); }

  /// For unique_particles, return the index of a site given the particle type
  /// and the site name, which is local to the particle type.
  /// If the particle type is -1, the name must have the same index in all
  /// particle types that have it.
  /// If the name is empty, return the index of the first site.
  int site_name_to_index(const int particle_type,
                         const std::string& site_name) const;

  /// For unique_particles, return the name of a site given the site index.
  const std::string& site_index_to_name(const int particle_type,
    const int site_index) const;

  /// For unique_types, return the properties of a site type.
  const Properties& site_type_properties(const int site_type) const;

  /// For unique_type, return the name of a given site type.
  const std::string& site_type_to_name(const int site_type) const;

  /// For unique_type, return index of a given site type name.
  int site_type_name_to_index(const std::string& site_type_name) const;
  
  /// For unique_type, return the name given the index.
  int name_to_index(const std::string& name) const;
  
  /// For unique_type, return the index given the name.
  const std::string& index_to_name(const int index) const;
  
  // Return contiguous copies of the sites for optimized loops.
  const SiteArrays& site_arrays() const { return arrays_; }

  /// Return the dimension of the site positions (0 if empty).
  int dimension() const { return dimension_; }

  /// Return the coordinate of a site in a given dimension.
  double site_coord(const int particle_index, const int site_index,
                    const int dim) const {
    const int index = arrays_.first_site[particle_index] + site_index;
    if (dim == 0) return arrays_.x[index];
    if (dim == 1) return arrays_.y[index];
    return arrays_.z[index];
  }

  /// Set position to that of a site, without allocation if sized.
  void site_position(const int particle_index, const int site_index,
                     Position * position) const {
    if (position->dimension() != dimension_) {
      position->set_to_origin(dimension_);
    }
    const int index = arrays_.first_site[particle_index] + site_index;
    double * coord = position->get_coord()->data();
    if (dimension_ > 0) coord[0] = arrays_.x[index];
    if (dimension_ > 1) coord[1] = arrays_.y[index];
    if (dimension_ > 2) coord[2] = arrays_.z[index];
  }

  /// Return the position of a site in human readable format (e.g., for DEBUG).
  std::string site_position_str(const int particle_index,
                                const int site_index) const;

  /// Set positions to those of the sites of a particle.
  void site_positions(const int particle_index,
                      std::vector<Position> * positions) const;

  /// Return the type of a site.
  int site_type(const int particle_index, const int site_index) const {
    return arrays_.type[arrays_.first_site[particle_index] + site_index]; }

  /// Return true if the site is physically present (e.g., not partially
  /// regrown). Sites are added as physical.
  bool is_site_physical(const int particle_index, const int site_index) const {
    return arrays_.is_physical[arrays_.first_site[particle_index] + site_index]
      != 0; }

  /// Return true if the site is anisotropic (has orientation).
  bool is_site_anisotropic(const int particle_index,
                           const int site_index) const {
    return arrays_.is_anisotropic[arrays_.first_site[particle_index] +
                                  site_index] != 0; }

  /// Set euler to the orientation of a site.
  void site_euler(const int particle_index, const int site_index,
                  Euler * euler) const {
    const int index = arrays_.first_site[particle_index] + site_index;
    euler->set(arrays_.phi[index], arrays_.theta[index], arrays_.psi[index]); }

  /// For unique_types, return true if the site type is anisotropic.
  bool is_site_type_anisotropic(const int site_type) const;

  /// Return the name of a site.
  const std::string& site_name(const int particle_index,
                               const int site_index) const {
    return arrays_.name[arrays_.first_site[particle_index] + site_index]; }

  /// Set names to those of the sites of a particle.
  void site_names(const int particle_index,
                  std::vector<std::string> * names) const;

  /// Return the properties of a site.
  const Properties& site_properties(const int particle_index,
                                    const int site_index) const {
    return arrays_.properties[arrays_.first_site[particle_index] +
                              site_index]; }

  /// Set properties to those of the sites of a particle.
  void site_properties(const int particle_index,
                       std::vector<Properties> * properties) const;

  /// Set types to those of the sites of a particle.
  void site_types(const int particle_index, std::vector<int> * types) const;

  /// Return the number of sites of a given type in a particle.
  int num_sites_of_type(const int particle_index, const int site_type) const;

  // Set the type of a particle, but not of its sites.
  void set_particle_type(const int particle, const int type) {
    particles_[particle].set_type(type); }

  // Set the orientation of a site, which makes the site anisotropic.
  void set_euler(const int particle, const int site, const Euler& euler) {
    const int index = arrays_.first_site[particle] + site;
    arrays_.phi[index] = euler.phi();
    arrays_.theta[index] = euler.theta();
    arrays_.psi[index] = euler.psi();
    arrays_.is_anisotropic[index] = 1; }

  /// Return the cell of a site in a cell list, or -1 if the site is not in
  /// that cell list.
  int site_cell(const int particle_index, const int site_index,
                const int cell_list) const {
    if (cell_list >= static_cast<int>(arrays_.cell.size())) return -1;
    return arrays_.cell[cell_list][arrays_.first_site[particle_index] +
                                   site_index]; }

  // Set the cell of a site in a cell list.
  void set_cell(const int particle, const int site, const int cell_list,
                const int cell);

  void serialize(std::ostream& ostr) const;
  explicit ParticleFactory(std::istream& istr);

 private:
  std::vector<Particle> particles_;

  // The positions, site types, physical and anisotropic flags, orientations,
  // cells, site names and site properties are only stored in arrays_.
  // Every function that adds or removes particles or sites in particles_ must
  // also update arrays_ (see check_arrays_).
  SiteArrays arrays_;
  int dimension_ = 0;
  void set_dimension_(const std::vector<Position>& positions);
  void set_coords_(const int index, const Position& position);
  void append_to_arrays_(const int particle_index,
                         const std::vector<Position>& positions,
                         const std::vector<int>& site_types,
                         const std::vector<std::string>& site_names,
                         const std::vector<Properties>& site_properties);
  Properties * get_site_properties_(const int particle_index,
                                    const int site_index) {
    return &arrays_.properties[arrays_.first_site[particle_index] +
                               site_index]; }
  // Rebuild arrays_ from particles_, with site data from the old
  // arrays by the given index of each new site in the old arrays.
  void rebuild_arrays_(const SiteArrays& old,
                       const std::vector<int>& old_index);
  void check_arrays_() const;

  std::vector<std::string> names_;
  bool unique_particles_ = false;
  bool unique_types_ = false;
  std::shared_ptr<ModelParams> model_params_;

  // For unique_types, return the site type of the given name, or -1.
  int site_type_index_(const std::string& site_type_name) const;
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_PARTICLE_FACTORY_H_
