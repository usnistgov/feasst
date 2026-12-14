
#ifndef FEASST_MODELS_STILLINGER_WEBER_H_
#define FEASST_MODELS_STILLINGER_WEBER_H_

#include "math/include/table.h"
#include "system/include/model_two_body.h"
#include "system/include/model_three_body.h"
#include "configuration/include/model_param.h"

namespace feasst {

class ModelParams;

/**
\rst
The Stillinger-Weber three-body model.\ :footcite:p:`stillinger_computer_1985`
This implementation was inspired by LAMMPS.\ :footcite:p:`thompson_lammps_2022`
\endrst

See https://docs.lammps.org/pair_sw.html

  \f$U_2(r_{ij}) = A_{ij}\epsilon_{ij}\left[B_{ij}\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{P_{ij}}-\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{Q_{ij}}\right]\exp\left(\frac{\sigma_{ij}}{r_{ij}-r_{c,ij}}\right)\f$

  \f$U_3(r_{ij}, r_{ik}, \theta_{ijk}) = \lambda_{ijk} \epsilon_{ijk}(\cos\theta_{ijk} - \cos\theta_{0,ijk})^2\exp\left(\frac{\gamma_{ij} \sigma_{ij}}{r_{ij}-r_{c,ij}}\right)\exp\left(\frac{\gamma_{ik} \sigma_{ik}}{r_{ik}-r_{c,ik}}\right)\f$

  where \f$\cos\theta_{ijk} = \frac{\vec{r}_{ij} \cdot \vec{r}_{ik}}{|\vec{r}_{ij}| |\vec{r}_{ik}|}\f$, \f$r_{c,ij}\f$ is the CutOff distance between site types \f$i\f$ and \f$j\f$, \f$U_2 = 0\f$ when \f$r_{ij} > r_{c,ij}\f$ and \f$U_3 = 0\f$ if \f$r_{ij} > r_{c,ij}\f$ or \f$r_{ik} > r_{c,ik}\f$.

  The current implementation does not handle generic three-body parameters
  and mixing rules.
  Thus, the following assumptions:

  1. \f$\epsilon_{ijk} = \epsilon_{ij}\f$

  2. \f$\lambda_{ijk}\f$ is a constant and given by an input argument sw_lambda.

  3. \f$\theta_{0,ijk}\f$ is a constant and given by an input argument sw_theta_degrees.

\rst
References:

.. footbibliography::
\endrst
 */
class StillingerWeber : public ModelThreeBody {
 public:
  //@{
  /** @name Arguments
    - sw_lambda: the constant value of the three-body parameter above
      (default: 23.15).
    - sw_theta_degrees: the constant value of the three-body parameter above in
      units of degrees (default: 109.47).
    - sw_table_size: size of forward-difference-interpolated table (default: 0).
      If 0, do not use table. The three-body table is 10 times smaller.
    - sw_table_hs: when using table and r < threshold*sigma, return
      NEAR_INFINITY (default: 0.5).
   */
  explicit StillingerWeber(argtype args = argtype());
  explicit StillingerWeber(argtype * args);

  //@}
  /** @name Public Functions
   */
  //@{

  void precompute(Configuration * config, ModelParams * params) override;
  void restore_derived(Configuration * config, ModelParams * params) override;

  double energy3body(
      const Position& r12,
      const Position& r13,
      const double squared_distance12,
      const double squared_distance13,
      const int type1,
      const int type2,
      const int type3,
      const ModelParams& model_params) override;

  /**
    Return the radial part of the three-body term between two sites,
    \f$\exp\left(\frac{\gamma_{ij} \sigma_{ij}}{r_{ij}-r_{c,ij}}\right)\f$,
    as computed in energy3body (e.g., from the table if sw_table_size > 0),
    which is zero at and beyond the cutoff.
   */
  double radial3body(
      const double distance,
      const int type1,
      const int type2,
      const ModelParams& model_params) const;

  /// Return the constant three-body parameter lambda.
  double sw_lambda() const { return sw_lambda_; }

  /// Return the cosine of the constant three-body parameter theta.
  double cos_sw_theta() const { return cos_sw_theta_; }

  ModelTwoBody * two_body() const;
  std::shared_ptr<Model> create(std::istream& istr) const override {
    return std::make_shared<StillingerWeber>(istr); }
  std::shared_ptr<Model> create(argtype * args) const override {
    return std::make_shared<StillingerWeber>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit StillingerWeber(std::istream& istr);
  virtual ~StillingerWeber();

  //@}
 private:
  int gamma_index_ = -1;
  double sw_lambda_, cos_sw_theta_;
  int sw_table_size_;
  double sw_table_hs_;
  int tabulated_size_ = 0;

  // 3 body table
  std::vector<std::vector<Table1D> > exp_g_drc_;

  void build_tables_(Configuration * config, ModelParams * params);
};

/*
 * The two body implementation of the Stillinger-Weber potential.
 */
class StillingerWeberTwoBody : public ModelTwoBody {
 public:
  StillingerWeberTwoBody();

  void precompute(Configuration * config, ModelParams * params) override;

  double energy(
      const double squared_distance,
      const int type1,
      const int type2,
      const ModelParams& model_params) override;

  std::shared_ptr<Model> create(std::istream& istr) const override {
    return std::make_shared<StillingerWeberTwoBody>(istr); }
  std::shared_ptr<Model> create(argtype * args) const override {
    return std::make_shared<StillingerWeberTwoBody>(); }
  void serialize(std::ostream& ostr) const override;
  explicit StillingerWeberTwoBody(std::istream& istr);
  virtual ~StillingerWeberTwoBody() {}

 private:
  int a_sw_index_ = -1, b_sw_index_ = -1, p_sw_index_ = -1, q_sw_index_ = -1;
};

/**
 The A_sw parameter has the default mixing rule:
 \f$ A_{ij} = \sqrt{A_i A_j} \f$
 */
class AStillingerWeber : public ModelParam {
 public:
  AStillingerWeber() : ModelParam() { class_name_ = "A_sw"; }
  std::shared_ptr<ModelParam> create(std::istream& istr) const override {
    return std::make_shared<AStillingerWeber>(istr); }
//  std::shared_ptr<ModelParam> create(argtype * args) const override {
//    return std::make_shared<AStillingerWeber>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit AStillingerWeber(std::istream& istr);
  virtual ~AStillingerWeber() {}
 private:
  double mix_(const double value1, const double value2) override;
};

/**
 The B_sw parameter has the default mixing rule:
 \f$ B_{ij} = \sqrt{B_i B_j} \f$
 */
class BStillingerWeber : public ModelParam {
 public:
  BStillingerWeber() : ModelParam() { class_name_ = "B_sw"; }
  std::shared_ptr<ModelParam> create(std::istream& istr) const override {
    return std::make_shared<BStillingerWeber>(istr); }
//  std::shared_ptr<ModelParam> create(argtype * args) const override {
//    return std::make_shared<BStillingerWeber>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit BStillingerWeber(std::istream& istr);
  virtual ~BStillingerWeber() {}
 private:
  double mix_(const double value1, const double value2) override;
};

/**
 The P_sw parameter has the default mixing rule:
 \f$ P_{ij} = \sqrt{P_i P_j} \f$
 */
class PStillingerWeber : public ModelParam {
 public:
  PStillingerWeber() : ModelParam() { class_name_ = "P_sw"; }
  std::shared_ptr<ModelParam> create(std::istream& istr) const override {
    return std::make_shared<PStillingerWeber>(istr); }
//  std::shared_ptr<ModelParam> create(argtype * args) const override {
//    return std::make_shared<PStillingerWeber>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit PStillingerWeber(std::istream& istr);
  virtual ~PStillingerWeber() {}
 private:
  double mix_(const double value1, const double value2) override;
};

/**
 The Q_sw parameter has the default mixing rule:
 \f$ Q_{ij} = \sqrt{Q_i Q_j} \f$
 */
class QStillingerWeber : public ModelParam {
 public:
  QStillingerWeber() : ModelParam() { class_name_ = "Q_sw"; }
  std::shared_ptr<ModelParam> create(std::istream& istr) const override {
    return std::make_shared<QStillingerWeber>(istr); }
//  std::shared_ptr<ModelParam> create(argtype * args) const override {
//    return std::make_shared<QStillingerWeber>(args); }
  void serialize(std::ostream& ostr) const override;
  explicit QStillingerWeber(std::istream& istr);
  virtual ~QStillingerWeber() {}
 private:
  double mix_(const double value1, const double value2) override;
};

}  // namespace feasst

#endif  // FEASST_MODELS_STILLINGER_WEBER_H_
