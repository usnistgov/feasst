*************************
Particle files and units
*************************

A particle file describes one type of particle: an atom, molecule, colloid or coarse-grained model.
For example, ``particle/lj.txt`` is a Lennard-Jones particle with a single site:

.. literalinclude:: lj.txt

Each section has a name (e.g., "Site Types"), an empty line, one line per entry and another empty line.
The format is inspired by `LAMMPS data files <https://docs.lammps.org/read_data.html>`_, with the differences listed at the bottom of this page.
More examples are in the ``particle`` directory and in the ``particle`` directories of the plugins (``find /path/to/feasst -type d -name particle``).

Site Types
================

Each site type line may have a list of properties given by a name and value.
The format for each line (e.g., each site type) in this section is as follows:

[site type name] [name_0]=[value_0] ... [name_n]=[value_n]

All names are strings and all values are floating point numbers.
After the site type name, the following names are typically the ones described in :cpp:class:`ModelParams <feasst::ModelParams>`, such as sigma, epsilon, cutoff and charge.
The use of these parameters depends on the chosen models.
For example, :cpp:class:`LennardJones <feasst::LennardJones>` or :cpp:class:`SquareWell <feasst::SquareWell>`.

Site types are global by name: when more than one particle type is used, a site type with the same name as a site type of a previous particle type is the same site type, and must have the same properties.
Site type names that are numbers, as in older particle files, are a deprecated exception: a number that was already used by a previous particle type is instead named [number]@[particle type name] (e.g., 0@1), with a warning.
Give site types names (e.g., the chemistry) so that they are shared.
To give a particle type its own copies of its site types, such as to load the same file twice with different parameters, see the argument distinct_site_types of :cpp:class:`Configuration <feasst::Configuration>`.
Site, bond, angle and dihedral names are local to the particle type.

Other more complex models may utilize a custom defined ModelParam, such as :cpp:class:`patch_angle <feasst::PatchAngle>` as shown in /path/to/feasst/plugin/patch/particle/patch_one.fstprt.
In addition, the name "director" is described in :cpp:class:`VisitModelInnerPatch <feasst::VisitModelInnerPatch>`.

Sites
======

The format for each line in this section is as follows:

[site name] [site type name] [x-position] [y-position] [z-position]

The site type must match one of those listed in Site Types.
The z-position is not required if two-dimensional.

Bond, Angle and Dihedral Types
======================================

The format for each line in this section is as follows:

[bond type name] [bond class name] [name_0]=[value_0] ... [name_n]=[value_n]

All names are strings and all values are floating point numbers.
The names are described for each bond class, such as :cpp:class:`RigidBond <feasst::RigidBond>`, :cpp:class:`AngleHarmonic <feasst::AngleHarmonic>` and :cpp:class:`DihedralTraPPE <feasst::DihedralTraPPE>`.

Bonds
=======

The format for each line (i.e., each bond) in this section is as follows:

[bond name] [bond type name] [site name i] [site name j]

Angles
======

The format for each line (i.e., each angle) in this section is as follows:

[angle name] [angle type name] [site name i] [site name j] [site name k]

Note that site j is the vertex of the defined angle.
In 2D, angles are defined clockwise, such that angles ijk and kji are not the same.
For more information on the angle definition, see :cpp:func:`vertex_angle_radians <feasst::Position::vertex_angle_radians()>`.

Dihedrals
==========

The format for each line (i.e., each dihedral) in this section is as follows:

[dihedral name] [dihedral type name] [site name i] [site name j] [site name k] [site name l]

Dihedral angles are signed and in the range (-180, 180] degrees, where 0 is cis and 180 is trans.
The order of the sites is reversible: ijkl and lkji have the same sign.
For more information on the dihedral definition, see :cpp:func:`torsion_angle_radians <feasst::Position::torsion_angle_radians()>`.

Comments
==========

For comments at the beginning of the file, begin each comment line with the "#" character.
Otherwise, comments can only be added between sections.
Use caution when adding comments anywhere else in the file.

Dimensions
================

A two-dimensional particle can be initialized by providing the following line: "2 dimensions"

Mixing Files
================

Site Types and mixing rules may be input with the model_param_file argument to :cpp:class:`Configuration <feasst::Configuration>`.
If mixing parameters are not provided, Lorentz-Berthelot mixing rules are assumed.
Parameter values can be verified with :cpp:class:`WriteModelParams <feasst::WriteModelParams>`.

Units
================

FEASST does not assume units, except in the charge plugin.
Use one consistent set of units of your choosing:

* Length: positions in particle files, the Domain and output :cpp:class:`FileXYZ <feasst::FileXYZ>` files.
* Energy: epsilon-like parameters. ``beta`` in :cpp:class:`ThermoParams <feasst::ThermoParams>` is inverse energy, ``chemical_potential`` is energy and ``pressure`` is energy per volume.
* The :doc:`charge plugin </plugin/charge/README>` assumes charge in elementary charges, energy in kJ/mol (so beta in mol/kJ) and length in Angstroms.

Differences from LAMMPS
========================

LAMMPS data files are defined here: https://docs.lammps.org/read_data.html

The particle files used by FEASST have the following major differences:

- atoms in LAMMPS are analogous to sites in FEASST.
- molecules in LAMMPS are analogous to particles in FEASST.
- the numbers of sites, bonds, etc. are not given explicitly but instead determined by the number of entries in the corresponding sections.
- FEASST particle files contain only one particle.
- characters are case sensitive.
- the number of spaces between characters does not matter.
- LMP Coeffs sections were replaced by Types sections, with very different formatting as described above.
- "2 dimensions" may be specified in the file for a 2D particle.
- FEASST particle files contain no information about the :cpp:class:`Domain <feasst::Domain>` boundaries.
- The "Sites" section has the following three major differences: (1) these files describe only one particle so, unlike LAMMPS, molecule index is not included, (2) charge is a site-type property, and thus is not given for each site and (3) wrapping is not included.

