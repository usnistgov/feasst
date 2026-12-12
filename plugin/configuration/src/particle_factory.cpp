#include <algorithm>
#include <string>
#include <iostream>
#include "utils/include/debug.h"
#include "utils/include/utils.h"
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

// Return the index of the first site of each site type, in order.
static std::vector<int> unique_site_indices(const std::vector<int>& site_types) {
  std::vector<int> indices, types;
  for (int index = 0; index < static_cast<int>(site_types.size()); ++index) {
    const int type = site_types[index];
    if (!find_in_list(type, types)) {
      types.push_back(type);
      indices.push_back(index);
    }
  }
  return indices;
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
  // compute types and also check none are skipped.
  const int num_site_type = num_site_types();
  const int num_particle_type = num_particle_types();
  Particle particle_copy = particle;
  std::vector<Position> positions_copy;
  std::vector<int> types_copy;
  std::vector<std::string> names_copy;
  std::vector<Properties> properties_copy;
  if (unique_types_) {
    for (const int index : unique_site_indices(site_types)) {
      positions_copy.push_back(positions[index]);
      types_copy.push_back(site_types[index]);
      names_copy.push_back(site_names[index]);
      properties_copy.push_back(site_properties[index]);
    }
    particle_copy.remove_non_unique_types(site_types);
    names_.push_back(name);
  } else {
    positions_copy = positions;
    types_copy = site_types;
    names_copy = site_names;
    properties_copy = site_properties;
  }
  if (unique_particles_) {
    for (int& type : types_copy) {
      type += num_site_type;
    }
    particle_copy.set_type(num_particle_type);
  }
  if (!unique_types_ && !unique_particles_) {
    particle_copy.clear_names();
    std::fill(names_copy.begin(), names_copy.end(), std::string());
  }
  particles_.push_back(particle_copy);
  append_to_arrays_(num() - 1, positions_copy, types_copy, names_copy,
                    properties_copy);
  if (unique_types_ || unique_particles_) {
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

void ParticleFactory::rename_nonunique_(const std::vector<std::string>& names,
    const std::string& original_name, const std::string& prop, const std::string& file_name,
    const int max_warn, int * num_warn, std::string * name) {
  DEBUG("name " << *name << " names " << feasst_str(names));
  int num_attempts = 0;
  while (find_in_list(*name, names)) {
    DEBUG("renaming " << *name << " to: " << *name << "-");
    if (num_attempts > 1e2) {
      *name = *name + "-"; // faster than stoi + to_string
    } else {
      try {
        int index = std::stoi(*name);
        *name = std::to_string(index + 1);
      } catch (...) {
        *name = *name + "-";
      }
    }
    ASSERT(num_attempts < 1e6, "error");
    ++num_attempts;
    if (*num_warn < max_warn && !find_in_list(*name, names)) {
      std::string type = "name";
      if (unique_types_) type = "type";
      std::cout << "# Renamed " << prop << " " << type << ":" <<
        original_name << "->" << *name << " for particle_type:" << num() - 1 <<
        " in:" << file_name << std::endl;
     *num_warn += 1;
    }
    if (*num_warn == max_warn) {
      std::cout << "# ... and so on (suppressed following rename warnings)" << std::endl;
      *num_warn += 1;
    }
  }
}

void ParticleFactory::add(const std::string file_name, const std::string name) {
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

  DEBUG("Assign per-site properties from the data file:" << file_name);
  if (unique_types_) {
    std::vector<Position> unique_positions;
    std::vector<int> unique_types;
    std::vector<std::string> unique_names;
    for (const int index : unique_site_indices(types)) {
      unique_positions.push_back(positions[index]);
      unique_types.push_back(types[index]);
      unique_names.push_back(site_names[index]);
    }
    positions = unique_positions;
    particle.remove_non_unique_types(types);
    types = unique_types;
    site_names = unique_names;
    properties.resize(site_names.size());
    FileParticle().read_properties(file_name, &particle, &site_names,
                                   &properties);
  }

  add(particle, positions, types, site_names, properties, name);

  if (unique_types_ || unique_particles_) {
    DEBUG("Ensure all site, bond, angle and dihedral names are unique");
    int num_warn = 0, max_warn = 2e0;
    std::vector<std::string> snames, bnames, anames, dnames;
    for (int pindex = 0; pindex < num(); ++pindex) {
      Particle& particle = particles_[pindex];
      DEBUG("particle.type() " << particle.type());
      for (int isite = 0; isite < particle.num_sites(); ++isite) {
        std::string * site_name =
          &arrays_.name[arrays_.first_site[pindex] + isite];
        std::string name = *site_name, original_name = name;
        rename_nonunique_(snames, original_name, "Site", file_name, max_warn, &num_warn, &name);
        *site_name = name;
        snames.push_back(name);
      }
      for (int ibond = 0; ibond < particle.num_bonds(); ++ibond) {
        Bond * bond = particle.get_bond(ibond);
        std::string name = bond->name(), original_name = name;
        rename_nonunique_(bnames, original_name, "Bond", file_name, max_warn, &num_warn, &name);
        bond->set_name(name);
        bnames.push_back(bond->name());
      }
      for (int iangle = 0; iangle < particle.num_angles(); ++iangle) {
        Angle * angle = particle.get_angle(iangle);
        std::string name = angle->name(), original_name = name;
        rename_nonunique_(anames, original_name, "Angle", file_name, max_warn, &num_warn, &name);
        angle->set_name(name);
        anames.push_back(angle->name());
      }
      for (int idihedral = 0; idihedral < particle.num_dihedrals(); ++idihedral) {
        Dihedral * dihedral = particle.get_dihedral(idihedral);
        std::string name = dihedral->name(), original_name = name;
        rename_nonunique_(dnames, original_name, "Dihedral", file_name, max_warn, &num_warn, &name);
        dihedral->set_name(name);
        dnames.push_back(dihedral->name());
      }
    }
  }

  DEBUG("Update model parameters only after the particle has been filtered.");
  if (unique_types_) {
    site_properties(num() - 1, &properties);
    model_params_->add(properties);
  }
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

void ParticleFactory::serialize(std::ostream& ostr) const {
  feasst_serialize_version(700, ostr);
  feasst_serialize_fstobj(particles_, ostr);
  feasst_serialize(dimension_, ostr);
  feasst_serialize(arrays_.x, ostr);
  feasst_serialize(arrays_.y, ostr);
  feasst_serialize(arrays_.z, ostr);
  feasst_serialize(arrays_.type, ostr);
  feasst_serialize(std::vector<int>(arrays_.is_physical.begin(),
                                    arrays_.is_physical.end()), ostr);
  feasst_serialize(arrays_.name, ostr);
  feasst_serialize(arrays_.phi, ostr);
  feasst_serialize(arrays_.theta, ostr);
  feasst_serialize(arrays_.psi, ostr);
  feasst_serialize(std::vector<int>(arrays_.is_anisotropic.begin(),
                                    arrays_.is_anisotropic.end()), ostr);
  feasst_serialize(arrays_.cell, ostr);
  feasst_serialize_fstobj(arrays_.properties, ostr);
  feasst_serialize(names_, ostr);
  feasst_serialize(unique_particles_, ostr);
  feasst_serialize(unique_types_, ostr);
  feasst_serialize(model_params_, ostr);
}

ParticleFactory::ParticleFactory(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 700, "unrecognized version: " << version);
  feasst_deserialize_fstobj(&particles_, istr);
  feasst_deserialize(&dimension_, istr);
  SiteArrays old;
  feasst_deserialize(&old.x, istr);
  feasst_deserialize(&old.y, istr);
  feasst_deserialize(&old.z, istr);
  feasst_deserialize(&old.type, istr);
  std::vector<int> is_physical;
  feasst_deserialize(&is_physical, istr);
  old.is_physical.assign(is_physical.begin(), is_physical.end());
  feasst_deserialize(&old.name, istr);
  feasst_deserialize(&old.phi, istr);
  feasst_deserialize(&old.theta, istr);
  feasst_deserialize(&old.psi, istr);
  std::vector<int> is_anisotropic;
  feasst_deserialize(&is_anisotropic, istr);
  old.is_anisotropic.assign(is_anisotropic.begin(), is_anisotropic.end());
  feasst_deserialize(&old.cell, istr);
  feasst_deserialize_fstobj(&old.properties, istr);
  std::vector<int> old_index(old.x.size());
  for (int index = 0; index < static_cast<int>(old_index.size()); ++index) {
    old_index[index] = index;
  }
  rebuild_arrays_(old, old_index);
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
  model_params_->set(filename, site_type_names);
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

int ParticleFactory::site_name_to_index(const std::string& site_name,
    int * particle_index) const {
  ASSERT(unique_particles_, "only logical to use for unique_particles");
  for (int pindex = 0; pindex < num(); ++pindex) {
    const Particle& part = particles_[pindex];
    for (int site_index = 0; site_index < part.num_sites(); ++site_index) {
      if (this->site_name(pindex, site_index) == site_name) {
        if (particle_index) *particle_index = pindex;
        return site_index;
      }
    }
  }
  FATAL("Could not find a site_name: " << site_name);
}

const std::string& ParticleFactory::site_index_to_name(const int particle_type,
    const int site_index) const {
  ASSERT(unique_particles_, "only logical to use for unique_particles");
  return site_name(particle_type, site_index);
}

int ParticleFactory::site_type_to_particle_type(const int site_type) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  int particle_type = 0;
  int prev = 0;
  ASSERT(num() > 0, "No particles defined.");
  for (int site = 0; site <= site_type; ++site) {
    const int num_sites = particle(particle_type).num_sites();
    if (site >= num_sites + prev) {
      prev += num_sites;
      ++particle_type;
    }
  }
  ASSERT(particle_type < num(), "particle_type: " << particle_type);
  return particle_type;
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

int ParticleFactory::site_type_name_to_index(const std::string& site_type_name) const {
  ASSERT(unique_types_, "only logical to use for unique_types");
  for (int index = 0; index < static_cast<int>(arrays_.name.size());
       ++index) {
    if (arrays_.name[index] == site_type_name) {
      return index;
    }
  }
  FATAL("site_type_name:" << site_type_name << " not found.");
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
