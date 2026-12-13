"""Common functions from MEM calculations.
"""

import numpy

from cryspy.A_functions_base.function_1_matrices import (
    calc_mRmCmRT,
    calc_vector_product,
)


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


def calc_factor_in_front_of_density_for_fm(mult_i, np, volume,
                                           moment_2d, phase_3d, axis=2):
    """Factor V_i in front of the density in the magnetic structure factor F_M = sum V_i den_i.

    V_i = V_uc / (N_s N_p) mult_i sum_s moment_2d[i, s] phase_3d[hkl, i, s],
    where N_s is the number of symmetry elements and N_p the number of points
    in the unit cell.

    Parameters
    ----------
    mult_i : numpy.ndarray
        Multiplicity of the points of the asymmetric unit, shape (n_point,).
    np : int
        Number of points of the grid in the unit cell.
    volume : float
        Volume of the unit cell, in Å^3.
    moment_2d : tuple
        Three Cartesian components of the moment of a point for every symmetry
        element, each of shape (n_point, n_symm) (calc_moment_2d_by_susceptibility).
    phase_3d : numpy.ndarray
        Phases of the reflections, shape (n_hkl, n_point, n_symm)
        (calc_phase_3d).
    axis : int
        Axis summed over: 2 sums over the symmetry elements.

    Returns
    -------
    tuple
        Three Cartesian components of V_i, complex, each of shape
        (n_hkl, n_point) for axis = 2.
    """
    # number of symmetry elements
    ns = phase_3d.shape[2]

    # [ind]
    m_rho = (volume*1./float(ns*np))*mult_i

    # [ind, symm]
    m_2d_1, m_2d_2, m_2d_3 = moment_2d
    t_2d_1, t_2d_2, t_2d_3 = m_rho[:, numpy.newaxis] * m_2d_1, \
        m_rho[:, numpy.newaxis] * m_2d_2, m_rho[:, numpy.newaxis] * m_2d_3

    # [hkl, ind, symm]
    v_hkl_3d_1 = t_2d_1[numpy.newaxis, :, :] * phase_3d[:, :, :]
    v_hkl_3d_2 = t_2d_2[numpy.newaxis, :, :] * phase_3d[:, :, :]
    v_hkl_3d_3 = t_2d_3[numpy.newaxis, :, :] * phase_3d[:, :, :]
    v_hkl_2d_1 = v_hkl_3d_1.sum(axis=axis)
    v_hkl_2d_2 = v_hkl_3d_2.sum(axis=axis)
    v_hkl_2d_3 = v_hkl_3d_3.sum(axis=axis)
    return v_hkl_2d_1, v_hkl_2d_2, v_hkl_2d_3


def calc_moment_perp(k_hkl, moment_2d):
    """Component of vectors perpendicular to the scattering vector: k x (m x k).

    Parameters
    ----------
    k_hkl : tuple
        Cartesian components of the unit vector along the scattering vector of
        every reflection; the products use it as given, so it must be of unit
        length (Cell.calc_k_loc gives it).
    moment_2d : tuple
        Cartesian components of the vectors, each of a shape that broadcasts
        with the components of k_hkl, such as (n_hkl, n_point).

    Returns
    -------
    tuple
        The three Cartesian components of the perpendicular part.
    """
    k_1, k_2, k_3 = k_hkl
    k_norm = numpy.sqrt(numpy.square(k_1) + numpy.square(k_2) +
                        numpy.square(k_3))
    k_norm[k_norm == 0.] = 1.
    k_1, k_2, k_3 = k_1/k_norm, k_2/k_norm, k_3/k_norm
    h_1 = calc_vector_product(moment_2d, k_hkl)
    moment_perp = calc_vector_product(k_hkl, h_1)
    return moment_perp


def transfer_to_density_3d(np_indexes, density, n_xyz, r_ij, b_i):
    """Density on the whole grid of the unit cell from the points of the asymmetric unit.

    Every point is moved by every symmetry element onto the grid, and its
    density is written at the new place.

    Parameters
    ----------
    np_indexes : tuple
        Indexes i_x, i_y, i_z of the points on the grid, integer arrays of shape
        (n_point,).
    density : numpy.ndarray
        Density of the points, shape (n_point,).
    n_xyz : tuple
        Numbers of points of the grid along a, b, c.
    r_ij : tuple
        Components r_11, r_12, ..., r_33 of the rotation matrices of the
        symmetry elements, each of shape (n_symm,).
    b_i : tuple
        Components b_1, b_2, b_3 of their translations (fractions of the cell),
        each of shape (n_symm,).

    Returns
    -------
    numpy.ndarray
        Density on the grid, shape n_xyz; zero where no point arrives.
    """
    (n_x, n_y, n_z) = n_xyz
    (i_x, i_y, i_z) = np_indexes
    den_3d = numpy.zeros(n_xyz)
    for r_11, r_12, r_13, r_21, r_22, r_23, r_31, r_32, r_33, b_1, b_2, b_3 \
            in zip(*r_ij, *b_i):
        np_ind_x = numpy.mod((numpy.around((
            i_x*r_11 + i_y*r_12 + i_z*r_13 + n_x*b_1).astype(float), 0)
            ).astype(int), n_x)
        np_ind_y = numpy.mod((numpy.around((
            i_x*r_21 + i_y*r_22 + i_z*r_23 + n_y*b_2).astype(float), 0)
            ).astype(int), n_y)
        np_ind_z = numpy.mod((numpy.around((
            i_x*r_31 + i_y*r_32 + i_z*r_33 + n_z*b_3).astype(float), 0)
            ).astype(int), n_z)
        den_3d[np_ind_x, np_ind_y, np_ind_z] = density
    return den_3d


def transfer_to_chi_3d(np_indexes, chi_11, chi_22, chi_33, chi_12, chi_13,
                       chi_23, n_xyz, r_ij, b_i):
    """Susceptibility tensor on the whole grid of the unit cell from the asymmetric unit.

    Every point is moved by every symmetry element onto the grid, and its
    tensor is turned there: chi' = R chi R^T.

    Parameters
    ----------
    np_indexes : tuple
        Indexes i_x, i_y, i_z of the points on the grid, integer arrays of shape
        (n_point,).
    chi_11 : numpy.ndarray
        Component chi_11 of the susceptibility of the points, shape (n_point,).
    chi_22 : numpy.ndarray
        Component chi_22.
    chi_33 : numpy.ndarray
        Component chi_33.
    chi_12 : numpy.ndarray
        Component chi_12.
    chi_13 : numpy.ndarray
        Component chi_13.
    chi_23 : numpy.ndarray
        Component chi_23.
    n_xyz : tuple
        Numbers of points of the grid along a, b, c.
    r_ij : tuple
        Components r_11, r_12, ..., r_33 of the rotation matrices of the
        symmetry elements, each of shape (n_symm,).
    b_i : tuple
        Components b_1, b_2, b_3 of their translations (fractions of the cell),
        each of shape (n_symm,).

    Returns
    -------
    tuple
        Six arrays chi_11, chi_22, chi_33, chi_12, chi_13, chi_23 on the grid,
        each of shape n_xyz.
    """
    (n_x, n_y, n_z) = n_xyz
    (i_x, i_y, i_z) = np_indexes
    chi_3d_11, chi_3d_22 = numpy.zeros(n_xyz), numpy.zeros(n_xyz)
    chi_3d_33, chi_3d_12 = numpy.zeros(n_xyz), numpy.zeros(n_xyz)
    chi_3d_13, chi_3d_23 = numpy.zeros(n_xyz), numpy.zeros(n_xyz)

    for r_11, r_12, r_13, r_21, r_22, r_23, r_31, r_32, r_33, b_1, b_2, b_3 \
            in zip(*r_ij, *b_i):
        np_ind_x = numpy.mod((numpy.around((
            i_x*r_11 + i_y*r_12 + i_z*r_13 + n_x*b_1).astype(float), 0)
            ).astype(int), n_x)
        np_ind_y = numpy.mod((numpy.around((
            i_x*r_21 + i_y*r_22 + i_z*r_23 + n_y*b_2).astype(float), 0)
            ).astype(int), n_y)
        np_ind_z = numpy.mod((numpy.around((
            i_x*r_31 + i_y*r_32 + i_z*r_33 + n_z*b_3).astype(float), 0)
            ).astype(int), n_z)
        chi_out = calc_mRmCmRT(
            (r_11, r_12, r_13, r_21, r_22, r_23, r_31, r_32, r_33),
            (chi_11, chi_12, chi_13, chi_12, chi_22, chi_23, chi_13, chi_23,
             chi_33))
        chi_11_rot, chi_12_rot, chi_13_rot, chi_21_rot, chi_22_rot, \
            chi_23_rot, chi_31_rot, chi_32_rot, chi_33_rot = chi_out
        chi_3d_11[np_ind_x, np_ind_y, np_ind_z] = chi_11_rot
        chi_3d_22[np_ind_x, np_ind_y, np_ind_z] = chi_22_rot
        chi_3d_33[np_ind_x, np_ind_y, np_ind_z] = chi_33_rot
        chi_3d_12[np_ind_x, np_ind_y, np_ind_z] = chi_12_rot
        chi_3d_13[np_ind_x, np_ind_y, np_ind_z] = chi_13_rot
        chi_3d_23[np_ind_x, np_ind_y, np_ind_z] = chi_23_rot
    return chi_3d_11, chi_3d_22, chi_3d_33, chi_3d_12, chi_3d_13, chi_3d_23
