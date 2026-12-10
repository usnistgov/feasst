
#ifndef FEASST_MODELS_DIHEDRAL_TRAPPE_H_
#define FEASST_MODELS_DIHEDRAL_TRAPPE_H_

#include <memory>
#include "system/include/bond_four_body.h"

namespace feasst {

/**
  See the Dihedral section of http://trappe.oit.umn.edu/

  \f$U(\phi)=c_0+c_1[1+\cos(\phi)]+c_2[1-\cos(2\phi)]+c_3[1+\cos(3\phi)]\f$
 */
class DihedralTraPPE : public BondFourBody {
 public:
  DihedralTraPPE() {}
  double energy(const double radians, const Bond& dihedral) const override;
  double minimum_energy(const Dihedral& dihedral) const override;

  /// Same as BondFourBody::random_dihedral_radians, but with the parameters
  /// read once instead of for each attempt.
  double random_dihedral_radians(const Dihedral& dihedral, const double beta,
    const int dimension, Random * random) const override;
  bool is_mirror_symmetric(const Dihedral& dihedral) const override {
    return true; }
  std::shared_ptr<BondFourBody> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit DihedralTraPPE(std::istream& istr);
  virtual ~DihedralTraPPE() {}

 protected:
  void serialize_dihedral_trappe_(std::ostream& ostr) const;
};

inline std::shared_ptr<DihedralTraPPE> MakeDihedralTraPPE() {
  return std::make_shared<DihedralTraPPE>();
}

}  // namespace feasst

#endif  // FEASST_MODELS_DIHEDRAL_TRAPPE_H_
