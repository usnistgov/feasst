
#ifndef FEASST_MODELS_DIHEDRAL_PERIODIC_H_
#define FEASST_MODELS_DIHEDRAL_PERIODIC_H_

#include <memory>
#include "system/include/bond_four_body.h"

namespace feasst {

/**
  Periodic dihedral with phase shifts, as used in CHARMM and AMBER.

  \f$U(\phi)=\sum_{n=1}^6 k_n[1+\cos(n\phi-\delta_n)]\f$

  The following parameters are given in Dihedral Types, where n is an integer
  from 1 to 6:

  - k[n]: the energy, \f$k_n\f$.
    Terms that are not given are zero, but there must be at least one.
  - delta[n]_degrees: the phase shift, \f$\delta_n\f$, in degrees (default: 0).
    This requires k[n].

  For example, "0 DihedralPeriodic k1=0.5 k2=2 delta2_degrees=180".

  All terms for the same four sites must be given in one Dihedral Type.
  The usual 1/2 factor (e.g., \f$V_n/2\f$ in AMBER) is not included, but can be
  incorporated into k[n] manually by the user input to the particle file.

  The dihedral is signed (see Position::torsion_angle_radians).
  Thus, a phase shift other than 0 or 180 is not symmetric for mirror images.
 */
class DihedralPeriodic : public BondFourBody {
 public:
  DihedralPeriodic() {}
  double energy(const double radians, const Bond& dihedral) const override;

  /// Return a lower bound, which is the sum of the minimum of each term.
  double minimum_energy(const Dihedral& dihedral) const override;
  bool is_mirror_symmetric(const Dihedral& dihedral) const override;
  std::shared_ptr<BondFourBody> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit DihedralPeriodic(std::istream& istr);
  virtual ~DihedralPeriodic() {}

 protected:
  void serialize_dihedral_periodic_(std::ostream& ostr) const;
};

inline std::shared_ptr<DihedralPeriodic> MakeDihedralPeriodic() {
  return std::make_shared<DihedralPeriodic>();
}

}  // namespace feasst

#endif  // FEASST_MODELS_DIHEDRAL_PERIODIC_H_
