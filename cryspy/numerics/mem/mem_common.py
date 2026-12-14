"""Common functions from MEM calculations.
"""

import numpy


def calc_index_atom_symmetry_closest_to_fract_xyz(
        fract_xyz, fract_atom_xyz, r_ij, b_i, cell):
    """Atom and symmetry element whose image is the closest to every point.

    The basin of an atom is the set of points closer to it than to any other
    atom of the unit cell; distances are taken over the nearest periodic image.

    Parameters
    ----------
    fract_xyz : numpy.ndarray
        Fractional coordinates of the points, shape (n_point, 3).
    fract_atom_xyz : numpy.ndarray
        Fractional coordinates of the atoms of the asymmetric unit, shape
        (n_atom, 3).
    r_ij : tuple
        Components r_11, r_12, ..., r_33 of the rotation matrices of the
        symmetry elements, each of shape (n_symm,).
    b_i : tuple
        Components b_1, b_2, b_3 of their translations (fractions of the cell),
        each of shape (n_symm,).
    cell : Cell
        The unit cell, for the distances in Å.

    Returns
    -------
    index_atom : numpy.ndarray
        Index of the closest atom, shape (n_point,), integers from 0 to
        n_atom - 1.
    index_symmetry : numpy.ndarray
        Index of the symmetry element giving the closest image, shape
        (n_point,).
    distance : numpy.ndarray
        Distance to the closest image, in Å, shape (n_point,).
    """
    r_11, r_12, r_13, r_21, r_22, r_23, r_31, r_32, r_33 = r_ij
    b_1, b_2, b_3 = b_i
    atom_x, atom_y, atom_z = fract_atom_xyz[:, 0], fract_atom_xyz[:, 1], \
        fract_atom_xyz[:, 2]
    fract_x, fract_y, fract_z = numpy.mod(fract_xyz[:, 0], 1.), \
        numpy.mod(fract_xyz[:, 1], 1.), numpy.mod(fract_xyz[:, 2], 1.)

    # 2d dimension [atoms, symmetry]
    f_at_x = numpy.mod(
        r_11[numpy.newaxis, :]*atom_x[:, numpy.newaxis] +
        r_12[numpy.newaxis, :]*atom_y[:, numpy.newaxis] +
        r_13[numpy.newaxis, :]*atom_z[:, numpy.newaxis] +
        b_1[numpy.newaxis, :], 1.)
    f_at_y = numpy.mod(
        r_21[numpy.newaxis, :]*atom_x[:, numpy.newaxis] +
        r_22[numpy.newaxis, :]*atom_y[:, numpy.newaxis] +
        r_23[numpy.newaxis, :]*atom_z[:, numpy.newaxis] +
        b_2[numpy.newaxis, :], 1.)
    f_at_z = numpy.mod(
        r_31[numpy.newaxis, :]*atom_x[:, numpy.newaxis] +
        r_32[numpy.newaxis, :]*atom_y[:, numpy.newaxis] +
        r_33[numpy.newaxis, :]*atom_z[:, numpy.newaxis] +
        b_3[numpy.newaxis, :], 1.)

    val_x = fract_x[:, numpy.newaxis, numpy.newaxis]-f_at_x[numpy.newaxis, :,
                                                            :]
    flag_x_05 = numpy.abs(val_x) > 0.5
    flag_x_sign = numpy.where(val_x >= 0.0, -1.0, 1.0)
    val_x_1 = numpy.where(flag_x_05, val_x+flag_x_sign, val_x)

    val_y = fract_y[:, numpy.newaxis, numpy.newaxis]-f_at_y[numpy.newaxis, :,
                                                            :]
    flag_y_05 = numpy.abs(val_y) > 0.5
    flag_y_sign = numpy.where(val_y >= 0.0, -1.0, 1.0)
    val_y_1 = numpy.where(flag_y_05, val_y+flag_y_sign, val_y)

    val_z = fract_z[:, numpy.newaxis, numpy.newaxis]-f_at_z[numpy.newaxis, :,
                                                            :]
    flag_z_05 = numpy.abs(val_z) > 0.5
    flag_z_sign = numpy.where(val_z >= 0.0, -1.0, 1.0)
    val_z_1 = numpy.where(flag_z_05, val_z+flag_z_sign, val_z)

    # 3d dimension [fractions, atoms, symmetry]
    p_x, p_y, p_z = cell.calc_position_by_coordinate(val_x_1, val_y_1, val_z_1)

    dist_sq_3d = numpy.square(p_x) + numpy.square(p_y) + numpy.square(p_z)
    dist_sq_2d_over_sym = numpy.min(dist_sq_3d, axis=2)
    dist_sq_2d_over_at = numpy.min(dist_sq_3d, axis=1)

    ind_at = numpy.argmin(dist_sq_2d_over_sym, axis=1)
    ind_sym = numpy.argmin(dist_sq_2d_over_at, axis=1)
    dist_sq = numpy.min(dist_sq_2d_over_sym, axis=1)
    distance = numpy.sqrt(dist_sq)

    return ind_at, ind_sym, distance

