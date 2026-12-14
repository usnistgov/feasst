#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <iostream>
#include <sstream>
#include "utils/include/debug.h"
#include "utils/include/utils.h"
#include "utils/include/io.h"
#include "utils/include/max_precision.h"
#include "utils/include/serialize.h"
#include "math/include/histogram.h"
#include "math/include/utils_math.h"
#include "configuration/include/model_params.h"
#include "configuration/include/group.h"
#include "configuration/include/file_particle.h"
#include "configuration/include/particle_factory.h"

namespace feasst {

ParticleFactory::ParticleFactory() {
  model_params_ = std::make_shared<ModelParams>();
}

void ParticleFactory::set_dimension_(const std::vector<Position>& positions) {
  for (const Position& position : positions) {
    const int dim = position.dimension();
    if (dimension_ == 0) {
      dimension_ = dim;
    }
    ASSERT(dim == dimension_, "Particles have a mix of 2D and 3D");
  }
}

void ParticleFactory::set_coords_(const int index, const Position& position) {
  const int dimension = position.dimension();
  arrays_.x[index] = dimension > 0 ? position.coord(0) : 0.;
  arrays_.y[index] = dimension > 1 ? position.coord(1) : 0.;
  arrays_.z[index] = dimension > 2 ? position.coord(2) : 0.;
}

std::string ParticleFactory::site_position_str(const int particle_index,
    const int site_index) const {
  Position position;
  site_position(particle_index, site_index, &position);
  return position.str();
}

void ParticleFactory::site_positions(const int particle_index,
    std::vector<Position> * positions) const {
  const int num_sites = particles_[particle_index].num_sites();
  positions->resize(num_sites);
  for (int site_index = 0; site_index < num_sites; ++site_index) {
    site_position(particle_index, site_index, &(*positions)[site_index]);
  }
}

void ParticleFactory::site_types(const int particle_index,
    std::vector<int> * types) const {
  const int first = arrays_.first_site[particle_index];
  const int num_sites = particles_[particle_index].num_sites();
  types->assign(arrays_.type.begin() + first,
                arrays_.type.begin() + first + num_sites);
}

bool ParticleFactory::is_site_type_anisotropic(const int site_type) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  ASSERT(site_type < static_cast<int>(arrays_.is_anisotropic.size()),
    "site_type: " << site_type << " is not present.");
  return arrays_.is_anisotropic[site_type] != 0;
}

void ParticleFactory::site_names(const int particle_index,
    std::vector<std::string> * names) const {
  const int first = arrays_.first_site[particle_index];
  const int num_sites = particles_[particle_index].num_sites();
  names->assign(arrays_.name.begin() + first,
                arrays_.name.begin() + first + num_sites);
}

int ParticleFactory::num_sites_of_type(const int particle_index,
    const int site_type) const {
  const int first = arrays_.first_site[particle_index];
  const int num_sites = particles_[particle_index].num_sites();
  int num = 0;
  for (int index = first; index < first + num_sites; ++index) {
    if (arrays_.type[index] == site_type) {
      ++num;
    }
  }
  return num;
}

void ParticleFactory::site_properties(const int particle_index,
    std::vector<Properties> * properties) const {
  const int first = arrays_.first_site[particle_index];
  const int num_sites = particles_[particle_index].num_sites();
  properties->assign(arrays_.properties.begin() + first,
                     arrays_.properties.begin() + first + num_sites);
}

void ParticleFactory::append_to_arrays_(const int particle_index,
    const std::vector<Position>& positions,
    const std::vector<int>& site_types,
    const std::vector<std::string>& site_names,
    const std::vector<Properties>& site_properties) {
  const Particle& part = particles_[particle_index];
  ASSERT(static_cast<int>(positions.size()) == part.num_sites(),
    "the number of positions: " << positions.size() << " does not match the "
    << "number of sites: " << part.num_sites());
  ASSERT(static_cast<int>(site_types.size()) == part.num_sites(),
    "the number of site types: " << site_types.size() << " does not match the "
    << "number of sites: " << part.num_sites());
  ASSERT(static_cast<int>(site_names.size()) == part.num_sites(),
    "the number of site names: " << site_names.size() << " does not match the "
    << "number of sites: " << part.num_sites());
  ASSERT(static_cast<int>(site_properties.size()) == part.num_sites(),
    "the number of site properties: " << site_properties.size() << " does not "
    << "match the number of sites: " << part.num_sites());
  set_dimension_(positions);
  arrays_.first_site.push_back(static_cast<int>(arrays_.type.size()));
  for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
    arrays_.x.push_back(0.);
    arrays_.y.push_back(0.);
    arrays_.z.push_back(0.);
    arrays_.type.push_back(site_types[site_index]);
    arrays_.particle.push_back(particle_index);
    arrays_.is_physical.push_back(1);
    arrays_.name.push_back(site_names[site_index]);
    arrays_.phi.push_back(0.);
    arrays_.theta.push_back(0.);
    arrays_.psi.push_back(0.);
    arrays_.is_anisotropic.push_back(
      site_properties[site_index].has("anisotropic") ? 1 : 0);
    arrays_.properties.push_back(site_properties[site_index]);
    for (std::vector<int>& cell : arrays_.cell) {
      cell.push_back(-1);
    }
    set_coords_(static_cast<int>(arrays_.x.size()) - 1, positions[site_index]);
  }
}

void ParticleFactory::rebuild_arrays_(const SiteArrays& old,
    const std::vector<int>& old_index) {
  arrays_ = SiteArrays();
  arrays_.cell.resize(old.cell.size());
  int new_index = 0;
  for (int particle_index = 0; particle_index < num(); ++particle_index) {
    const Particle& part = particles_[particle_index];
    arrays_.first_site.push_back(new_index);
    for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
      ASSERT(new_index < static_cast<int>(old_index.size()), "size error");
      const int index = old_index[new_index];
      arrays_.x.push_back(old.x[index]);
      arrays_.y.push_back(old.y[index]);
      arrays_.z.push_back(old.z[index]);
      arrays_.type.push_back(old.type[index]);
      arrays_.particle.push_back(particle_index);
      arrays_.is_physical.push_back(old.is_physical[index]);
      arrays_.name.push_back(old.name[index]);
      arrays_.phi.push_back(old.phi[index]);
      arrays_.theta.push_back(old.theta[index]);
      arrays_.psi.push_back(old.psi[index]);
      arrays_.is_anisotropic.push_back(old.is_anisotropic[index]);
      arrays_.properties.push_back(old.properties[index]);
      for (int cell_list = 0; cell_list < static_cast<int>(old.cell.size());
           ++cell_list) {
        arrays_.cell[cell_list].push_back(old.cell[cell_list][index]);
      }
      ++new_index;
    }
  }
  ASSERT(new_index == static_cast<int>(old_index.size()), "size error");
}

void ParticleFactory::check_arrays_() const {
  // Rebuild with the same positions and compare exactly.
  ParticleFactory expected;
  expected.particles_ = particles_;
  std::vector<int> old_index(arrays_.x.size());
  for (int index = 0; index < static_cast<int>(old_index.size()); ++index) {
    old_index[index] = index;
  }
  expected.rebuild_arrays_(arrays_, old_index);
  ASSERT(arrays_.first_site == expected.arrays_.first_site &&
         arrays_.particle == expected.arrays_.particle,
    "the particle indices in SiteArrays do not match the particles.");
}

void ParticleFactory::add(const Particle& particle,
    const std::vector<Position>& positions,
    const std::vector<int>& site_types,
    const std::vector<std::string>& site_names,
    const std::vector<Properties>& site_properties,
    const std::string name) {
  ASSERT(static_cast<int>(positions.size()) == particle.num_sites(),
    "the number of positions: " << positions.size() << " does not match the "
    << "number of sites: " << particle.num_sites());
  ASSERT(static_cast<int>(site_types.size()) == particle.num_sites(),
    "the number of site types: " << site_types.size() << " does not match the "
    << "number of sites: " << particle.num_sites());
  Particle particle_copy = particle;
  std::vector<std::string> names_copy = site_names;
  if (unique_types_) {
    names_.push_back(name);
  }
  if (unique_particles_) {
    particle_copy.set_type(num_particle_types());
  } else {
    particle_copy.clear_names();
    std::fill(names_copy.begin(), names_copy.end(), std::string());
  }
  particles_.push_back(particle_copy);
  append_to_arrays_(num() - 1, positions, site_types, names_copy,
                    site_properties);
  if (unique_particles_) {
    check_site_types();
  }
}

void ParticleFactory::add(const ParticleFactory& particles,
    const int particle_index, const std::string name) {
  std::vector<Position> positions;
  std::vector<int> types;
  std::vector<std::string> names;
  std::vector<Properties> properties;
  particles.site_positions(particle_index, &positions);
  particles.site_types(particle_index, &types);
  particles.site_names(particle_index, &names);
  particles.site_properties(particle_index, &properties);
  add(particles.particle(particle_index), positions, types, names, properties,
      name);
  if (!unique_types_) {
    Euler euler;
    for (int site = 0; site < particle(num() - 1).num_sites(); ++site) {
      set_site_physical(num() - 1, site,
                        particles.is_site_physical(particle_index, site));
      const int index = arrays_.first_site[num() - 1] + site;
      particles.site_euler(particle_index, site, &euler);
      arrays_.phi[index] = euler.phi();
      arrays_.theta[index] = euler.theta();
      arrays_.psi[index] = euler.psi();
      arrays_.is_anisotropic[index] =
        particles.is_site_anisotropic(particle_index, site) ? 1 : 0;
      for (int cell_list = 0;
           cell_list < static_cast<int>(particles.arrays_.cell.size());
           ++cell_list) {
        const int cell = particles.site_cell(particle_index, site, cell_list);
        if (cell != -1) {
          set_cell(num() - 1, site, cell_list, cell);
        }
      }
    }
  }
}

void ParticleFactory::set_cell(const int particle, const int site,
    const int cell_list, const int cell) {
  ASSERT(cell_list >= 0, "cell_list: " << cell_list);
  while (static_cast<int>(arrays_.cell.size()) <= cell_list) {
    arrays_.cell.emplace_back(arrays_.x.size(), -1);
  }
  arrays_.cell[cell_list][arrays_.first_site[particle] + site] = cell;
}

void ParticleFactory::check(const int dimension) const {
  check_arrays_();
  if (particles_.size() != 0) {
    ASSERT(dimension == -1 || dimension == dimension_, "dimension: " <<
      dimension << " does not match dimension of positions: " << dimension_);
    for (Particle particle : particles_) {
      particle.check();
    }
  }
}

void ParticleFactory::check_types(int * num_site_types,
    int * num_particle_types, int * num_bond_types, int * num_angle_types,
    int * num_dihedral_types) const {
  if (particles_.size() == 0) {
    *num_site_types = 0;
    *num_particle_types = 0;
    *num_bond_types = 0;
    *num_angle_types = 0;
    *num_dihedral_types = 0;
    return;
  }
  if (!unique_types_ && !unique_particles_) {
    return;
  }

  Histogram site_type;
  site_type.set_width_center(1, 0);
  Histogram particle_type(site_type), bond_type(site_type),
    angle_type(site_type), dihedral_type(site_type);
  for (const Particle& particle : particles_) {
    TRACE("particle type " << particle.type());
    particle_type.add(particle.type());
    for (const Bond& bond : particle.bonds()) bond_type.add(bond.type());
    for (const Angle& angle : particle.angles()) angle_type.add(angle.type());
    for (const Dihedral& dihedral : particle.dihedrals()) {
      dihedral_type.add(dihedral.type());
    }
  }
  for (const int type : arrays_.type) site_type.add(type);
  if (unique_particles_) {
    for (const double& value : site_type.histogram()) {
      ASSERT(value > 0, "particle skipped a site type");
    }
    for (const double& value : particle_type.histogram()) {
      ASSERT(value > 0, "skipped a particle type");
    }
    if (sum(bond_type.histogram()) > 0) {
      for (const double& value : bond_type.histogram()) {
        ASSERT(value > 0, "particle skipped a bond type");
      }
    }
    if (sum(angle_type.histogram()) > 0) {
      for (const double& value : angle_type.histogram()) {
        ASSERT(value > 0, "particle skipped an angle type");
      }
    }
    if (sum(dihedral_type.histogram()) > 0) {
      for (const double& value : dihedral_type.histogram()) {
        ASSERT(value > 0, "particle skipped an dihedral type");
      }
    }
  }
  *num_site_types = round(site_type.center_of_last_bin()) + 1;
  *num_particle_types = round(particle_type.center_of_last_bin()) + 1;
  *num_bond_types = round(bond_type.center_of_last_bin()) + 1;
  *num_angle_types = round(angle_type.center_of_last_bin()) + 1;
  *num_dihedral_types = round(dihedral_type.center_of_last_bin()) + 1;

//  // Check that all site names are unique
//  if (unique_types_) {
//    std::vector<std::string> names;
//    for (const Particle& particle : particles_) {
//      for (const Site& site : particle.sites()) {
//        ASSERT(!find_in_list(site.name(), names), "A site_type with name: " <<
//          site.name() << " is equivalent to a previous site_type name.");
//        names.push_back(site.name());
//      }
//    }
//  }
}

namespace {

// Return true if the name is an integer.
bool is_integer(const std::string& name) {
  if (name.empty()) return false;
  const size_t start = name[0] == '-' ? 1 : 0;
  return start < name.size() &&
    name.find_first_not_of("0123456789", start) == std::string::npos;
}

// Return a description of the properties that differ, or empty if equal.
std::string properties_difference(const Properties& existing,
                                  const Properties& added) {
  std::stringstream ss;
  ss << MAX_PRECISION;
  double value;
  for (int index = 0; index < static_cast<int>(existing.names().size());
       ++index) {
    const std::string& name = existing.names()[index];
    if (!added.value(name, &value)) {
      ss << name << " is only in the existing site type. ";
    } else if (value != existing.values()[index]) {
      ss << name << ":" << existing.values()[index] << "(existing)!=" << value
         << ". ";
    }
  }
  for (const std::string& name : added.names()) {
    if (!existing.value(name, &value)) {
      ss << name << " is only in the added site type. ";
    }
  }
  return ss.str();
}

}  // namespace

std::vector<int> ParticleFactory::add(const std::string file_name,
    const std::string name, const bool distinct_site_types,
    const std::vector<int>& global_site_types) {
  ASSERT(unique_particles_,
    "only add particles by file for defining allowed types");
  const ParticleFactory file_particles = FileParticle().read(file_name);
  Particle particle = file_particles.particle(0);
  std::vector<Position> positions;
  std::vector<int> types;
  std::vector<std::string> site_names;
  std::vector<Properties> properties;
  file_particles.site_positions(0, &positions);
  file_particles.site_types(0, &types);
  file_particles.site_names(0, &site_names);
  file_particles.site_properties(0, &properties);
  const int num_file_types = *std::max_element(types.begin(), types.end()) + 1;
  std::vector<int> global(num_file_types, -1);
  if (!unique_types_) {
    if (global_site_types.empty()) {
      for (int type = 0; type < num_file_types; ++type) {
        global[type] = num_site_types() + type;
      }
    } else {
      ASSERT(static_cast<int>(global_site_types.size()) == num_file_types,
        "size error");
      global = global_site_types;
    }
    for (int& type : types) type = global[type];
    add(particle, positions, types, site_names, properties, name);
    return global;
  }

  DEBUG("Assign per-site properties from the data file:" << file_name);
  ASSERT(global_site_types.empty(), "unique_types assigns the global types");
  // The first site of each site type, in the order of the site types.
  std::vector<int> unique_indices(num_file_types, -1);
  for (int index = static_cast<int>(types.size()) - 1; index >= 0; --index) {
    unique_indices[types[index]] = index;
  }
  particle.remove_non_unique_types(types);
  std::vector<std::string> type_names(num_file_types);
  properties.assign(num_file_types, Properties());
  FileParticle().read_properties(file_name, &particle, &type_names,
                                 &properties);

  DEBUG("Site types with the name of an existing type are that type.");
  std::vector<Position> new_positions;
  std::vector<int> new_types;
  std::vector<std::string> new_names;
  std::vector<Properties> new_properties;
  int next_type = num_site_types();
  bool has_zero = false;
  std::vector<std::string> not_shared_names;
  for (int file_type = 0; file_type < num_file_types; ++file_type) {
    if (unique_indices[file_type] == -1) continue;
    std::string type_name = type_names[file_type];
    // Numbers are not names of chemistry, so they are never shared.
    // This is deprecated, to move toward shared names.
    const bool numeric = is_integer(type_name);
    if (numeric && type_name == "0") has_zero = true;
    const bool not_shared = numeric && site_type_index_(type_name) != -1;
    if (not_shared && !distinct_site_types) {
      not_shared_names.push_back(type_name);
    }
    const bool distinct = distinct_site_types || not_shared;
    if (distinct) type_name += "@" + name;
    const int existing = site_type_index_(type_name);
    if (existing == -1) {
      global[file_type] = next_type;
      new_positions.push_back(positions[unique_indices[file_type]]);
      new_types.push_back(next_type);
      new_names.push_back(type_name);
      new_properties.push_back(properties[file_type]);
      ++next_type;
    } else {
      ASSERT(!distinct, "The site type:" << type_name <<
        " of particle type:" << name << " in file:" << file_name <<
        " already exists.");
      const std::string diff = properties_difference(
        arrays_.properties[existing], properties[file_type]);
      ASSERT(diff.empty(), "The site type:" << type_name << " in file:" <<
        file_name << " has different properties than the existing site type"
        << " of the same name. " << diff << "Site types of the same name are"
        << " the same type. Rename one of them or use the Configuration "
        << "argument distinct_site_types=" << name);
      global[file_type] = existing;
      particle.remove_site(0);
    }
  }
  if (has_zero || !not_shared_names.empty()) {
    std::stringstream ss;
    ss << "Deprecated numeric site type names in file:" << file_name << ". ";
    if (!not_shared_names.empty()) {
      ss << "The site types:" << feasst_str(not_shared_names) << " of "
         << "particle type:" << name << " were not shared with the previous "
         << "site types of the same number, but were named [number]@" << name
         << ". ";
    }
    ss << "Site types are shared between particle types by name, but numbers "
       << "are not, and this will be removed. Give the site types names "
       << "(e.g., the chemistry), or use distinct_site_types.";
    WARN(ss.str());
  }
  add(particle, new_positions, new_types, new_names, new_properties, name);

  DEBUG("Update model parameters only after the particle has been filtered.");
  model_params_->add(new_properties);
  return global;
}

int ParticleFactory::site_type_index_(const std::string& site_type_name)
    const {
  for (int index = 0; index < static_cast<int>(arrays_.name.size());
       ++index) {
    if (arrays_.name[index] == site_type_name) {
      return index;
    }
  }
  return -1;
}

ParticleFactory& ParticleFactory::unique_particles() {
  unique_particles_ = true;
  check_types();
  ASSERT(num_site_types() == 0, "set before adding particles");
  return *this;
}

ParticleFactory& ParticleFactory::unique_types() {
  unique_particles();  // one of each requires unique site types.
  unique_types_ = true;
  ASSERT(num_site_types() == 0, "set before adding particles");
  return *this;
}

int ParticleFactory::num_sites() const {
  int num = 0;
  for (const Particle& particle : particles_) {
    num += particle.num_sites();
  }
  return num;
}

int ParticleFactory::num_bonds() const {
  int num = 0;
  for (const Particle& particle : particles_) {
    num += particle.num_bonds();
  }
  return num;
}

int ParticleFactory::num_angles() const {
  int num = 0;
  for (const Particle& particle : particles_) {
    num += particle.num_angles();
  }
  return num;
}

int ParticleFactory::num_dihedrals() const {
  int num = 0;
  for (const Particle& particle : particles_) {
    num += particle.num_dihedrals();
  }
  return num;
}

void ParticleFactory::check_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
}

int ParticleFactory::check_site_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
  return num_site_types;
}

int ParticleFactory::check_particle_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
  return num_particle_types;
}

int ParticleFactory::check_bond_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
  return num_bond_types;
}

int ParticleFactory::check_angle_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
  return num_angle_types;
}

int ParticleFactory::check_dihedral_types() const {
  int num_site_types, num_particle_types, num_bond_types, num_angle_types,
      num_dihedral_types;
  check_types(&num_site_types, &num_particle_types,
              &num_bond_types, &num_angle_types, &num_dihedral_types);
  return num_dihedral_types;
}

void ParticleFactory::remove(const Group& group) {
  // record the index in the arrays of each remaining site, in order.
  std::vector<int> old_index;
  for (int index = 0; index < num(); ++index) {
    const Particle& part = particles_[index];
    if (group.is_in(part, index)) {
      for (const int site_index : group.site_indices(*this, index)) {
        old_index.push_back(arrays_.first_site[index] + site_index);
      }
    }
  }
  for (int index = num() - 1; index >= 0; --index) {
    Particle * part = &particles_[index];
    if (group.is_in(*part, index)) {
      for (int site = part->num_sites() - 1; site >= 0; --site) {
        if (!group.is_site_type_in(site_type(index, site))) {
          part->remove_site(site);
        }
      }
    } else {
      particles_.erase(particles_.begin() + index);
    }
  }
  const SiteArrays old = arrays_;
  rebuild_arrays_(old, old_index);
}

void ParticleFactory::replace_position(const int particle_index,
    const ParticleFactory& particles, const int replacement_index) {
  const int num_sites = particles_[particle_index].num_sites();
  ASSERT(num_sites == particles.particle(replacement_index).num_sites(),
    "size error");
  const int first = arrays_.first_site[particle_index];
  const int first2 = particles.arrays_.first_site[replacement_index];
  for (int site_index = 0; site_index < num_sites; ++site_index) {
    arrays_.x[first + site_index] = particles.arrays_.x[first2 + site_index];
    arrays_.y[first + site_index] = particles.arrays_.y[first2 + site_index];
    arrays_.z[first + site_index] = particles.arrays_.z[first2 + site_index];
  }
}

void ParticleFactory::replace_position(const int particle_index,
                                 const int site_index,
                                 const Position& replacement) {
  ASSERT(replacement.dimension() == dimension_, "dimension of replacement: "
    << replacement.dimension() << " != " << dimension_);
  set_coords_(arrays_.first_site[particle_index] + site_index, replacement);
}

void ParticleFactory::displace(const int particle_index,
    const Position& displacement) {
  const int dimension = displacement.dimension();
  const int first = arrays_.first_site[particle_index];
  const int num_sites = particles_[particle_index].num_sites();
  for (int index = first; index < first + num_sites; ++index) {
    if (dimension > 0) arrays_.x[index] += displacement.coord(0);
    if (dimension > 1) arrays_.y[index] += displacement.coord(1);
    if (dimension > 2) arrays_.z[index] += displacement.coord(2);
  }
}

void ParticleFactory::remove(const int particle_index) {
  ASSERT(particle_index < num(), "size error");
  std::vector<int> old_index;
  for (int index = 0; index < static_cast<int>(arrays_.x.size()); ++index) {
    if (arrays_.particle[index] != particle_index) {
      old_index.push_back(index);
    }
  }
  particles_.erase(particles_.begin() + particle_index);
  const SiteArrays old = arrays_;
  rebuild_arrays_(old, old_index);
}

namespace {

// Serialize the Particle and the site data that is usually the same for each
// Particle of a type.
void serialize_template(const Particle& particle, const SiteArrays& arrays,
    const int first_site, std::ostream& ostr) {
  particle.serialize(ostr);
  for (int site = first_site; site < first_site + particle.num_sites();
       ++site) {
    feasst_serialize(arrays.type[site], ostr);
    feasst_serialize(arrays.name[site], ostr);
    feasst_serialize(static_cast<int>(arrays.is_anisotropic[site]), ostr);
    arrays.properties[site].serialize(ostr);
  }
}

bool is_zero(const double value) {
  return value == 0. && !std::signbit(value);
}

}  // namespace

// Each Particle and the site type, name, is_anisotropic and properties of its
// sites are serialized once for each unique set, and then only the index of
// the set for each particle. Only the sites that are not physical, and the
// orientations that are not zero, are serialized.
void ParticleFactory::serialize(std::ostream& ostr) const {
  feasst_serialize_version(701, ostr);
  feasst_serialize(dimension_, ostr);
  std::map<std::string, int> template_index;
  std::vector<std::string> templates;
  std::vector<int> particle_template(num());
  for (int particle = 0; particle < num(); ++particle) {
    std::stringstream ss;
    serialize_template(particles_[particle], arrays_,
                       arrays_.first_site[particle], ss);
    auto inserted = template_index.insert({ss.str(),
      static_cast<int>(templates.size())});
    if (inserted.second) templates.push_back(ss.str());
    particle_template[particle] = inserted.first->second;
  }
  feasst_serialize(static_cast<int>(templates.size()), ostr);
  for (const std::string& temp : templates) ostr << temp;
  feasst_serialize(particle_template, ostr);
  feasst_serialize(arrays_.x, ostr);
  feasst_serialize(arrays_.y, ostr);
  feasst_serialize(arrays_.z, ostr);
  std::vector<int> not_physical, oriented;
  std::vector<double> orientation;
  for (int site = 0; site < static_cast<int>(arrays_.x.size()); ++site) {
    if (!arrays_.is_physical[site]) not_physical.push_back(site);
    if (!is_zero(arrays_.phi[site]) || !is_zero(arrays_.theta[site]) ||
        !is_zero(arrays_.psi[site])) {
      oriented.push_back(site);
      orientation.push_back(arrays_.phi[site]);
      orientation.push_back(arrays_.theta[site]);
      orientation.push_back(arrays_.psi[site]);
    }
  }
  feasst_serialize(not_physical, ostr);
  feasst_serialize(oriented, ostr);
  feasst_serialize(orientation, ostr);
  feasst_serialize(arrays_.cell, ostr);
  feasst_serialize(names_, ostr);
  feasst_serialize(unique_particles_, ostr);
  feasst_serialize(unique_types_, ostr);
  feasst_serialize(model_params_, ostr);
}

ParticleFactory::ParticleFactory(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 701, "ParticleFactory changed in v0.26.0 to store each "
    << "particle type once, and checkpoint files of older versions cannot be "
    << "restarted. Version: " << version);
  feasst_deserialize(&dimension_, istr);
  int num_templates;
  feasst_deserialize(&num_templates, istr);
  std::vector<Particle> template_particles;
  std::vector<SiteArrays> template_sites(num_templates);
  for (SiteArrays& sites : template_sites) {
    template_particles.push_back(Particle(istr));
    for (int site = 0; site < template_particles.back().num_sites(); ++site) {
      int type, is_anisotropic;
      std::string name;
      feasst_deserialize(&type, istr);
      feasst_deserialize(&name, istr);
      feasst_deserialize(&is_anisotropic, istr);
      sites.type.push_back(type);
      sites.name.push_back(name);
      sites.is_anisotropic.push_back(is_anisotropic);
      sites.properties.push_back(Properties(istr));
    }
  }
  std::vector<int> particle_template;
  feasst_deserialize(&particle_template, istr);
  for (const int temp : particle_template) {
    const SiteArrays& sites = template_sites[temp];
    particles_.push_back(template_particles[temp]);
    arrays_.first_site.push_back(static_cast<int>(arrays_.type.size()));
    for (int site = 0; site < static_cast<int>(sites.type.size()); ++site) {
      arrays_.type.push_back(sites.type[site]);
      arrays_.particle.push_back(num() - 1);
      arrays_.name.push_back(sites.name[site]);
      arrays_.is_anisotropic.push_back(sites.is_anisotropic[site]);
      arrays_.properties.push_back(sites.properties[site]);
    }
  }
  feasst_deserialize(&arrays_.x, istr);
  feasst_deserialize(&arrays_.y, istr);
  feasst_deserialize(&arrays_.z, istr);
  const int num_sites = static_cast<int>(arrays_.type.size());
  ASSERT(static_cast<int>(arrays_.x.size()) == num_sites, "size error");
  arrays_.is_physical.assign(num_sites, 1);
  arrays_.phi.assign(num_sites, 0.);
  arrays_.theta.assign(num_sites, 0.);
  arrays_.psi.assign(num_sites, 0.);
  std::vector<int> not_physical, oriented;
  std::vector<double> orientation;
  feasst_deserialize(&not_physical, istr);
  feasst_deserialize(&oriented, istr);
  feasst_deserialize(&orientation, istr);
  for (const int site : not_physical) arrays_.is_physical[site] = 0;
  for (int index = 0; index < static_cast<int>(oriented.size()); ++index) {
    const int site = oriented[index];
    arrays_.phi[site] = orientation[3*index];
    arrays_.theta[site] = orientation[3*index + 1];
    arrays_.psi[site] = orientation[3*index + 2];
  }
  feasst_deserialize(&arrays_.cell, istr);
  feasst_deserialize(&names_, istr);
  feasst_deserialize(&unique_particles_, istr);
  feasst_deserialize(&unique_types_, istr);
  feasst_deserialize(&model_params_, istr);
}

void ParticleFactory::scale_particle_positions(const int dimen,
    const double factor) {
  Position displacement;
  for (int index = 0; index < num(); ++index) {
    if (dimen == -1) {
      site_position(index, 0, &displacement);
      displacement.multiply(factor - 1.);
    } else {
      displacement.set_to_origin(dimension_);
      displacement.set_coord(dimen,
        (factor - 1)*site_coord(index, 0, dimen));
    }
    displace(index, displacement);
  }
}

void ParticleFactory::set_site_physical(const int particle, const int site,
    const bool phys) {
  ASSERT(particle < num(), "particle:" << particle << " >= number of particles:"
    << num());
  arrays_.is_physical[arrays_.first_site[particle] + site] = phys;
}

void ParticleFactory::replace_properties(const int particle_index,
    const int site_index,
    const Properties& replacement) {
  ASSERT(particle_index < num(), "particle_index:" << particle_index <<
    " is >= number of particles:" << num());
  *get_site_properties_(particle_index, site_index) = replacement;
}

const ModelParams& ParticleFactory::model_params() const {
  return *model_params_;
}

void ParticleFactory::add(const std::shared_ptr<ModelParam> param) {
  model_params_->add(param);
}

void ParticleFactory::set_model_param(const std::string name,
                     const int site_type,
                     const double value) {
  model_params_->set(name, site_type, value);
}

void ParticleFactory::set_model_param(const std::string name,
                     const int site_type1,
                     const int site_type2,
                     const double value) {
  model_params_->set(name, site_type1, site_type2, value);
}

void ParticleFactory::set_model_param(const std::string name,
    const std::string filename, std::vector<std::string> * site_type_names) {
  model_params_->set(name, filename, site_type_names);
}

void ParticleFactory::set_model_param(const std::string filename,
    std::vector<std::string> * site_type_names) {
  model_params_->set(filename, site_type_names, num() == 1);
}

void ParticleFactory::add_model_param(const std::string name,
                     const double value) {
  model_params_->add_property(name, value);
}

void ParticleFactory::add_or_set_model_param(const std::string name,
                            const double value) {
  model_params_->add_or_set_property(name, value);
}

void ParticleFactory::set_cutoff_min_to_sigma() {
  model_params_->set_cutoff_min_to_sigma();
}

void ParticleFactory::set_physical_constants(
    std::shared_ptr<PhysicalConstants> constants) {
  model_params_->set_physical_constants(constants);
}

int ParticleFactory::site_name_to_index(const int particle_type,
    const std::string& name) const {
  ASSERT(unique_particles_, "only logical to use for unique_particles");
  ASSERT(particle_type >= -1 && particle_type < num(), "particle_type:" <<
    particle_type << " is not in [-1, " << num() << ")");
  if (name.empty()) {
    ASSERT(num_sites() > 0, "no sites");
    return 0;
  }
  int found = -1;
  for (int ptype = 0; ptype < num(); ++ptype) {
    if (particle_type != -1 && ptype != particle_type) continue;
    const Particle& part = particles_[ptype];
    int found_in_type = -1;
    for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
      if (site_name(ptype, site_index) == name) {
        ASSERT(found_in_type == -1, "The site name:" << name << " is not "
          << "unique in particle type:" << ptype);
        found_in_type = site_index;
      }
    }
    if (found_in_type != -1) {
      ASSERT(found == -1 || found == found_in_type, "The site name:" << name
        << " has different indices in different particle types."
        << " Provide the particle type.");
      found = found_in_type;
    }
  }
  if (found != -1) return found;
  std::vector<std::string> names;
  for (int ptype = 0; ptype < num(); ++ptype) {
    if (particle_type != -1 && ptype != particle_type) continue;
    std::vector<std::string> pnames;
    site_names(ptype, &pnames);
    names.insert(names.end(), pnames.begin(), pnames.end());
  }
  const int index = str_to_int(name, false);
  ASSERT(num() == 1 && index >= 0 && index < num_sites(),
    "Could not find a site:" << name << " among:" << feasst_str(names) <<
    ". See the names in the particle file.");
  WARN("Deprecated site index:" << name << ". Use the name:" <<
    arrays_.name[index]);
  return index;
}

const std::string& ParticleFactory::site_index_to_name(const int particle_type,
    const int site_index) const {
  ASSERT(unique_particles_, "only logical to use for unique_particles");
  return site_name(particle_type, site_index);
}

const Properties& ParticleFactory::site_type_properties(
    const int site_type) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  ASSERT(site_type < static_cast<int>(arrays_.properties.size()),
    "site_type: " << site_type << " is not present.");
  return arrays_.properties[site_type];
}

const std::string& ParticleFactory::site_type_to_name(const int site_type) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  ASSERT(site_type < static_cast<int>(arrays_.name.size()),
    "site_type: " << site_type << " is not present.");
  return arrays_.name[site_type];
}

int ParticleFactory::site_type_name_to_index(
    const std::string& site_type_name) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  const int index = site_type_index_(site_type_name);
  if (index != -1) return index;
  const int type = str_to_int(site_type_name, false);
  ASSERT(num() == 1 && type >= 0 &&
         type < static_cast<int>(arrays_.name.size()),
    "Could not find a site_type_name:" << site_type_name << " among:" <<
    feasst_str(arrays_.name) << ". See the names in the particle file(s).");
  WARN("Deprecated site_type index:" << site_type_name << ". Use the name:" <<
    arrays_.name[type]);
  return type;
}

int ParticleFactory::name_to_index(const std::string& name) const {
  ASSERT(unique_types_, "only implemented for unique_types");
  for (int index = 0; index < num(); ++index) {
    if (names_[index] == name) {
      return index;
    }
  }
  FATAL("unrecognized particle name:" << name);
}

const std::string& ParticleFactory::index_to_name(const int index) const {
  ASSERT(unique_types_, "only implemented for unique_types");
  ASSERT(index < static_cast<int>(names_.size()), "error");
  return names_[index];
}

}  // namespace feasst
