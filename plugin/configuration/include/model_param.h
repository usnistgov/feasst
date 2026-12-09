
#ifndef FEASST_CONFIGURATION_MODEL_PARAM_H_
#define FEASST_CONFIGURATION_MODEL_PARAM_H_

#include <map>
#include <memory>
#include <vector>
#include <string>
#include "utils/include/revision.h"
#include "configuration/include/properties.h"

namespace feasst {

class ModelParams;
class PhysicalConstants;

typedef std::map<std::string, std::string> argtype;

/**
  Model parameters depend upon site types, such as epsilon, sigma, etc.
  These parameters may also be mixed between two different site types.
  Each model parameter has an assumed combining rule.
 */
class ModelParam {
 public:
  ModelParam() {}

  /// Add a new site type.
  void add(const double value);

  /// Set the value of the site type.
  void set(const int site_type, const double value) {
    values_[site_type] = value;
    touch_();
  }

  /// Add a new site type, given its properties. If the properties do not
  /// contain the model parameter, then add the default value.
  void add(const Properties& site_properties, const double default_value = 0);

  /// Add all site types, given the properties of each.
  void add(const std::vector<Properties>& site_properties);

  /// Compute the mixed values.
  void mix();

  /// Set the mixed value of the site types.
  void set_mixed(const int site_type1,
    const int site_type2,
    const double value);

  /// Compute and store the maximum mixed value.
  void set_max_and_mixed();

  /// Return the value.
  double value(const int type) const;

  /// Return the values.
  const std::vector<double>& values() const { return values_; }

  /// Return the mixed value.
  double mixed_value(const int type1, const int type2) const {
    return mixed_values_[type1][type2];
  }

  /// Return the mixed values.
  const std::vector<std::vector<double> >& mixed_values() const {
    return mixed_values_; }

  /// Return the number of values.
  int size() const { return static_cast<int>(values_.size()); }

  /// Return the maximum.
  double max() const { return max_value_; }

  /// Return the mixed maximum.
  double mixed_max() const;

  /// Return the revision number (see new_revision), which changes whenever
  /// the values or the mixed values change. It is not serialized.
  uint64_t revision() const { return revision_; }

  virtual double compute(const int type1, const int type2,
    const ModelParams& model_params) { return 0.; }

  virtual double compute(const int type1, const ModelParams& model_params) {
    return 0.; }

  /// Define new parameters modeled after the existing ones
  virtual void set_param(const ModelParams& existing);

  /// Return as a human readable string.
  std::string str(
     /// If provided, write the names of the site types instead of the indices.
     std::vector<std::string> * site_type_names = NULL) const;

  // serialize
  std::string class_name() const { return class_name_; }
  virtual void serialize(std::ostream& ostr) const;
  virtual std::shared_ptr<ModelParam> create(std::istream& istr) const;
  virtual std::shared_ptr<ModelParam> create(argtype * args) const;
  static std::map<std::string, std::shared_ptr<ModelParam> >& deserialize_map();
  static std::shared_ptr<ModelParam> deserialize(std::istream& istr);
  std::shared_ptr<ModelParam> factory(const std::string name, argtype * args);
  explicit ModelParam(std::istream& istr);
  virtual ~ModelParam() {}

 protected:
  std::string class_name_ = "ModelParam";
  void serialize_model_param_(std::ostream& ostr) const;

 private:
  uint64_t revision_ = new_revision();
  void touch_() { revision_ = new_revision(); }
  std::vector<double> values_;
  std::vector<std::vector<double> > mixed_values_;
  double max_value_;
  double max_mixed_value_;
  std::vector<std::vector<bool> > is_mixed_override_;

  /// Define combining rules in the derived class.
  /// The default is a simple average, unless one of the values is zero.
  virtual double mix_(const double value1, const double value2);

  // resize is_mixed_override_ by setting to false by default but not
  // overwriting any that were previously set to true.
  void override_resize_();

  // Return the registered object of this class (see deserialize_map), whose
  // combining rule is used to store only the mixed values that differ from
  // the rule, or NULL if the class is not registered.
  ModelParam * registered_() const;
  void serialize_mixed_(std::ostream& ostr) const;
  void deserialize_mixed_(std::istream& istr);
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_MODEL_PARAM_H_
