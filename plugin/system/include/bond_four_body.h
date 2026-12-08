
#ifndef FEASST_CONFIGURATION_BOND_FOUR_BODY_H_
#define FEASST_CONFIGURATION_BOND_FOUR_BODY_H_

#include <map>
#include <string>
#include <memory>

namespace feasst {

class Bond;
class Dihedral;
class Position;
class Random;

/**
  A four body bond is defined by four sites, i - j - k - l.
 */
class BondFourBody {
 public:
  BondFourBody() {}
  virtual double energy(const Position& ri, const Position& rj,
    const Position& rk, const Position& rl, const Dihedral& dihedral) const;

  /// Return the energy of the signed dihedral angle.
  /// See Position::torsion_angle_radians, which is in the range (-pi, pi].
  /// Because random_dihedral_radians may be in a different range, the energy
  /// must be the same when 2pi is added to the angle.
  virtual double energy(
    const double dihedral_radians,
    const Bond& dihedral) const = 0;

  /// Return true if the energies of an angle and its negative are always equal.
  /// If false, the energy may change when a particle is replaced by its mirror
  /// image (default: false).
  virtual bool is_mirror_symmetric(const Dihedral& dihedral) const {
    return false; }

  /// Return a lower bound of the energy for all dihedral angles (default: 0).
  /// This must be overridden if the energy may be negative, or else
  /// random_dihedral_radians will not sample the Boltzmann distribution.
  virtual double minimum_energy(const Dihedral& dihedral) const { return 0.; }

  /// Return a random angle in [0, 2pi) from the Boltzmann distribution.
  virtual double random_dihedral_radians(const Dihedral& dihedral,
    const double beta, const int dimension, Random * random) const;

  // serialize
  std::string class_name() const { return class_name_; }
  virtual void serialize(std::ostream& ostr) const;
  virtual std::shared_ptr<BondFourBody> create(std::istream& istr) const;
  static std::map<std::string, std::shared_ptr<BondFourBody> >& deserialize_map();
  static std::shared_ptr<BondFourBody> deserialize(std::istream& istr);
  virtual ~BondFourBody() {}

 protected:
  std::string class_name_ = "BondFourBody";

  void serialize_bond_four_body_(std::ostream& ostr) const;
  explicit BondFourBody(std::istream& istr);
};

}  // namespace feasst

#endif  // FEASST_CONFIGURATION_BOND_FOUR_BODY_H_
