
#ifndef FEASST_MODELS_DIHEDRAL_HARMONIC_H_
#define FEASST_MODELS_DIHEDRAL_HARMONIC_H_

#include <memory>
#include "system/include/bond_four_body.h"

namespace feasst {

/**
  U(angle) = k_energy_per_radian_sq*(angle - equilibrium_degrees)^2
  with parameters given in Dihedral Types.
  The angle is signed (see Position::torsion_angle_radians) and the difference,
  angle - equilibrium_degrees, is periodic and in the range [-180, 180] degrees.
  Thus, there is only one minimum.
  For example, equilibrium_degrees of -60 and 300 are equivalent, but 60 is the
  mirror image.

  The usual 1/2 factor is not included, but can be incorporated into
  the k parameter manually by the user input to the particle file.
 */
class DihedralHarmonic : public BondFourBody {
 public:
  DihedralHarmonic() {}
  double energy(const double radians, const Bond& dihedral) const override;
  bool is_mirror_symmetric(const Dihedral& dihedral) const override;
  std::shared_ptr<BondFourBody> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit DihedralHarmonic(std::istream& istr);
  virtual ~DihedralHarmonic() {}

 protected:
  void serialize_dihedral_harmonic_(std::ostream& ostr) const;
};

inline std::shared_ptr<DihedralHarmonic> MakeDihedralHarmonic() {
  return std::make_shared<DihedralHarmonic>();
}

}  // namespace feasst

#endif  // FEASST_MODELS_DIHEDRAL_HARMONIC_H_
