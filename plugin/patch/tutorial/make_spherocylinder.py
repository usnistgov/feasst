# write particle file
def hard_spherocylinder(length, diameter, file_name, suffix=''):
    """ Write a spherocylinder with site types C[suffix] (center) and D[suffix] (director).
        Use a different suffix for each size, because site types are shared by name. """
    with open(file_name, 'w') as f:
        fstprt_params = {'central_cut': length + diameter, 'length': length, 'diameter': diameter, 's': suffix}
        f.write("""# FEASST particle file

Site Types

C{s} sigma {diameter} epsilon 1.0 cutoff {central_cut}
D{s} sigma {diameter} epsilon 1.0 cutoff {diameter} director 1 spherocylinder_length {length}

Bond Types

C{s}D{s} RigidBond length 1.0 delta 0.000001

Sites

C{s}1 C{s} 0.0 0.0 0.0
D{s}1 D{s} 1.0 0.0 0.0

Bonds

C{s}1D{s}1 C{s}D{s} C{s}1 D{s}1""".format(**fstprt_params))

