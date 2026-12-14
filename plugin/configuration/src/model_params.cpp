
#include <cmath>
#include <algorithm>
#include "utils/include/file.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/serialize_extra.h"
#include "utils/include/utils.h"  // resize
#include "math/include/utils_math.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/model_params.h"

namespace feasst {

ModelParams::ModelParams() : PropertiedEntity() {
//  add(std::make_shared<Epsilon>());
//  add(std::make_shared<Sigma>());
//  add(std::make_shared<CutOff>());
//  add(std::make_shared<Charge>());
  set_physical_constants();
}

// void ModelParams::add(const Site site) {
//   std::vector<std::string> names = site.properties().names();
//   DEBUG("adding: " << feasst_str(names));
//   for (const std::string name : names) {
//     DEBUG("name: " << name);
//     std::shared_ptr<ModelParam> param = select_(name);
//     if (!param) {
//       // search for param in deserialize_map and add it
//       param = ModelParam().factory(name, NULL);
//     }
//     if (param) {
//       param->add(site);
// //    } else {
// //      auto param = std::make_shared<ModelParam>();
// //      param->set_name(name);
// //      param->add(site);
// //      add(param);
//     }
//   }
// }

void ModelParams::add(const std::vector<Properties>& site_properties) {
  DEBUG("adding");
  // new params added based on properties of unique site types
  for (const Properties& properties : site_properties) {
    for (const std::string& name : properties.names()) {
      if (ModelParam().deserialize_map().count(name) != 0) {
        bool found = false;
        for (std::shared_ptr<ModelParam> param : params_) {
          if (name == param->class_name()) {
            found = true;
          }
        }
        if (!found) {
          DEBUG("automatically adding " << name);
          factory_(name);
        }
      }
    }
  }

  for (std::shared_ptr<ModelParam> param : params_) {
    param->add(site_properties);
  }
  mix();
}

void ModelParams::mix() {
  for (std::shared_ptr<ModelParam> param : params_) {
    param->mix();
  }
}

int ModelParams::size() const {
  if (params_.size() == 0) {
    return 0;
  }
  int size = static_cast<int>(params_[0]->size());
  for (const std::shared_ptr<ModelParam>& param : params_) {
    ASSERT(size == static_cast<int>(param->size()), "size error");
  }
  return size;
}

int ModelParams::index(const std::string& param_name) const {
  for (int ind = 0; ind < static_cast<int>(params_.size()); ++ind) {
    const std::shared_ptr<ModelParam> param = params_[ind];
    ASSERT(param, "error");
    if (param->class_name() == param_name) {
      return ind;
    }
  }
  return -1;
  FATAL("unrecognized name(" << param_name << ")");
}

void ModelParams::select_error_(const int index) const {
  ASSERT(index >= 0, "The expected ModelParam was not found. "
    << "Check that the particle_type includes the parameters expected by "
    << "the given models. index: " << index);
  ASSERT(index < static_cast<int>(params_.size()),
    "index: " << index << " >= size: " << params_.size());
}

const ModelParam& ModelParams::select(const std::string& name) const {
  const int indx = index(name);
  ASSERT(indx != -1, "name: " << name << " not found in ModelParams.");
  return const_cast<const ModelParam&>(*params_[indx]);
}

void ModelParams::factory_(const std::string& name) {
  auto model_param = deep_copy_derived(ModelParam().deserialize_map()[name]);
  for (int i = 0; i < size(); ++i) {
    model_param->add(0.);  // add the default placeholder value
  }
  add(model_param);
}

std::shared_ptr<ModelParam> ModelParams::select_(
    const std::string param_name) {
  for (std::shared_ptr<ModelParam> param : params_) {
    if (param->class_name() == param_name) {
      return param;
    }
  }
  factory_(param_name);
  return params_.back();
}

void ModelParams::set(const std::string& name,
                      const int site_type,
                      const double value) {
  std::shared_ptr<ModelParam> param = select_(name);
  ASSERT(site_type >= 0 && site_type < param->size(), "site_type:" <<
    site_type << " is not in [0, " << param->size() << ")");
  param->set(site_type, value);
  mix();
}

void ModelParams::set(const std::string& name,
    const int site_type1,
    const int site_type2,
    const double value) {
  std::shared_ptr<ModelParam> param = select_(name);
  for (const int site_type : {site_type1, site_type2}) {
    ASSERT(site_type >= 0 && site_type < param->size(), "site_type:" <<
      site_type << " is not in [0, " << param->size() << ")");
  }
  param->set_mixed(site_type1, site_type2, value);
}

void ModelParams::set(const std::string& name, const std::string& filename,
    std::vector<std::string> * site_type_names) {
  WARN("Deprecated.");
  std::ifstream file(filename.c_str());
  ASSERT(file.good(), "cannot find file " << filename.c_str());
  std::shared_ptr<ModelParam> param = select_(name);
  const int size = param->size();
  int site_type1, site_type2;
  std::string stname1, stname2;
  double value;
  std::string line;
  bool read = true, found;
  while (read) {
    if (site_type_names) {
      file >> stname1 >> stname2 >> value;
      found = find_in_list(stname1, *site_type_names, &site_type1);
      ASSERT(found, "Could not find site type name:" << stname1);
      found = find_in_list(stname2, *site_type_names, &site_type2);
      ASSERT(found, "Could not find site type name:" << stname2);
    } else {
      file >> site_type1 >> site_type2 >> value;
    }
    DEBUG("site_type1 " << site_type1 << " site_type2 " << site_type2 <<
      " value " << value << " size " << size);
    ASSERT(site_type1 < size && site_type2 < size,
      "given site_type1:" << site_type1 << " or site_type2: " << site_type2
      << " >= size:" << size << ". The file seems to have more sites"
      << " than the current configuration.");
    param->set_mixed(site_type1, site_type2, value);
    std::getline(file, line);
    if (file.peek() == EOF) {
      read = false;
    }
  }
}

void ModelParams::set(const std::string& filename,
    std::vector<std::string> * site_type_names, const bool allow_index) {
  auto find_type = [&](const std::string& name, int * type) {
    if (find_in_list(name, *site_type_names, type)) return true;
    const int index = feasst::str_to_int(name, false);
    if (index < 0 || index >= static_cast<int>(site_type_names->size())) {
      return false;
    }
    if (!allow_index) {
      WARN("Ignored site type " << name << " in " << filename << " because it "
        << "is not one of the names:" << feasst_str(*site_type_names));
      return false;
    }
    WARN("Deprecated site type index:" << name << " in " << filename <<
      ". Use the name:" << (*site_type_names)[index]);
    *type = index;
    return true;
  };
  std::ifstream file(filename.c_str());
  ASSERT(file.good(), "cannot find file " << filename.c_str());
  std::string line;
  //std::getline(file, line);
  bool last_line = false;
  int num = 0;
  int site_type1 = -1, site_type2 = -1;
  std::shared_ptr<ModelParam> param;
  while (!last_line) {
    if (file.eof()) last_line = true;
    std::getline(file, line);
    ++num;
    ASSERT(num < 1e9, "The file:" << filename << " has too many lines " <<
      "or is otherwise improperly formatted.");
    DEBUG("line:" << line);
    if (line.front() != '#' && !line.empty()) {
      DEBUG("parsing");
      std::vector<std::string> vals = split(line, ' ');
      ASSERT(static_cast<int>(vals.size()) > 0, "err parsing line:" << line);
      param = select_(vals[0]);
      const int size = param->size();
      bool found1 = false, found2 = false;
      if (static_cast<int>(vals.size()) == 3) {
        if (site_type_names) {
          found1 = find_type(vals[1], &site_type1);
        } else {
          found1 = true;
          site_type1 = feasst::str_to_int(vals[1]);
        }
        ASSERT(site_type1 < size, "given site_type1:" << site_type1 <<
          " >= size:" << size << ". The file:"<<filename<<" seems to have more "
          << "sites than the current configuration:"<<param->size());
        if (found1) param->set(site_type1, feasst::str_to_double(vals[2]));
      } else if (static_cast<int>(vals.size()) == 4) {
        if (site_type_names) {
          found1 = find_type(vals[1], &site_type1);
          found2 = find_type(vals[2], &site_type2);
        } else {
          site_type1 = feasst::str_to_int(vals[1]);
          site_type2 = feasst::str_to_int(vals[2]);
        }
        ASSERT(site_type1 < size && site_type2 < size,
          "given site_type1:" << site_type1 << " or site_type2: " << site_type2
          << " >= size:" << size << ". The file:"<<filename<<" seems to have "
          << "more sites than the current configuration:"<<param->size());
        if (found1 && found2) {
          param->set_mixed(site_type1, site_type2, feasst::str_to_double(vals[3]));
        }
      } else {
        FATAL("Unrecognized ModelParams format for file:" << filename <<
          "on line:\"" << line << "\"");
      }
    }
  }
}

void ModelParams::set_physical_constants(
    std::shared_ptr<PhysicalConstants> constants) {
  physical_constants_ = constants;
  revision_ = new_revision();
}

uint64_t ModelParams::revision() const {
  // The revisions increase, so the largest changes if any of them changes.
  uint64_t revision = revision_;
  for (const std::shared_ptr<ModelParam>& param : params_) {
    revision = std::max(revision, param->revision());
  }
  return revision;
}

void ModelParams::add_property(const std::string& name, const double value) {
  PropertiedEntity::add_property(name, value);
  revision_ = new_revision();
}

void ModelParams::add_or_set_property(const std::string& name,
                                      const double value) {
  PropertiedEntity::add_or_set_property(name, value);
  revision_ = new_revision();
}

void ModelParams::set_property(const std::string& name, const double value) {
  PropertiedEntity::set_property(name, value);
  revision_ = new_revision();
}

void ModelParams::set_property(const int index, const double value) {
  PropertiedEntity::set_property(index, value);
  revision_ = new_revision();
}

void ModelParams::set_properties(const Properties& properties) {
  PropertiedEntity::set_properties(properties);
  revision_ = new_revision();
}

void ModelParams::check() const {
  const int size = params_.front()->size();
  for (std::shared_ptr<ModelParam> parm : params_) {
    ASSERT(size == parm->size(), "size mismatch for " << parm->class_name() <<
      " of " << size << " vs " << parm->size());
  }
  properties().check();
}

void ModelParams::serialize(std::ostream& ostr) const {
  PropertiedEntity::serialize(ostr);
  ostr << MAX_PRECISION;
  feasst_serialize_version(938, ostr);
  feasst_serialize(params_, ostr);
//  ostr << params_.size() << " ";
//  for (int index = 0; index < static_cast<int>(params_.size()); ++index) {
//    params_[index]->serialize(ostr);
//  }
  feasst_serialize_fstdr(physical_constants_, ostr);
}

ModelParams::ModelParams(std::istream& istr)
  : PropertiedEntity(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 938, "unrecognized version: " << version);
//  int num;
//  istr >> num;
//  params_.resize(num);
//  for (int index = 0; index < num; ++index) {
//    params_[index] = std::make_shared<ModelParam>(istr);
//  }
  feasst_deserialize_fstdr(&params_, istr);
  feasst_deserialize_fstdr(&physical_constants_, istr);
}

double Epsilon::mix_(const double value1, const double value2) {
  return std::sqrt(value1*value2);
}

void ModelParams::set_cutoff_min_to_sigma() {
  auto sigma = select_("sigma");
  auto cutoff = select_("cutoff");
  for (int itype = 0; itype < sigma->size(); ++itype) {
    const double isig = sigma->value(itype);
    DEBUG("isig " << isig);
    if (cutoff->value(itype) < isig) {
      DEBUG("setting " << itype << " sig " << isig);
      cutoff->set(itype, isig);
    }
    for (int jtype = 0; jtype < sigma->size(); ++jtype) {
      const double sig = sigma->mixed_value(itype, jtype);
      if (cutoff->mixed_value(itype, jtype) < sig) {
        DEBUG("setting " << itype << "-" << jtype << " sig " << sig);
        cutoff->set_mixed(itype, jtype, sig);
      }
    }
  }
  cutoff->set_max_and_mixed();
}

std::string ModelParams::str(std::vector<std::string> * site_type_names) const {
  std::stringstream ss;
  ss << "# This is a FEASST Configuration::model_param_file which may " <<
    "override the default Lorentz-Berthelot combining rules." << std::endl <<
    "# Each line has a 3- or 4-column space-separated format:" << std::endl <<
    "# [parameter] [site type] [value]" << std::endl <<
    "# [parameter] [site type 1] [site type 2] [value]" << std::endl << std::endl;
  for (const std::shared_ptr<ModelParam>& param : params_) {
    ss << param->str(site_type_names);
  }
  return ss.str();
}

// ModelParams::ModelParams(const ModelParams& params) : PropertiedEntity() {
//   FATAL("ModelParams copy constructor seems to have issues with shared_ptr");
//   for (int param = 0; param < static_cast<int>(params.params_.size());
//        ++param) {
//     add(params.params_[param]);
//   }
//   set_properties(params.properties());
//   set_physical_constants(params.physical_constants_);
// }

ModelParams ModelParams::deep_copy() const {
  return feasst::deep_copy(*this);
}

FEASST_MAPPER_RENAME(Epsilon, epsilon,);

void Epsilon::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(2048, ostr);
}

Epsilon::Epsilon(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 2048, "mismatch version: " << version);
}

FEASST_MAPPER_RENAME(Sigma, sigma,);

void Sigma::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(6095, ostr);
}

Sigma::Sigma(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 6095, "mismatch version: " << version);
}

FEASST_MAPPER_RENAME(CutOff, cutoff,);

void CutOff::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(2948, ostr);
}

CutOff::CutOff(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 2948, "mismatch version: " << version);
}

FEASST_MAPPER_RENAME(Charge, charge,);

void Charge::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  serialize_model_param_(ostr);
  feasst_serialize_version(1094, ostr);
}

Charge::Charge(std::istream& istr) : ModelParam(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 1094, "mismatch version: " << version);
}

const PhysicalConstants& ModelParams::physical_constants() const {
  return const_cast<PhysicalConstants&>(*physical_constants_);
}

void ModelParams::set_physical_constants() {
  set_physical_constants(MakeCODATA2018());
}

}  // namespace feasst
